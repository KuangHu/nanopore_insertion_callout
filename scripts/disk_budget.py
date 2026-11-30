#!/usr/bin/env python3
"""Run-wide disk budget on scratch: chunks reserve their peak before downloading, and wait.

Usage:
    disk_budget.py reserve --ledger DIR --chunk NAME --bytes N --budget B [--kept-cap C] [--failed-dir D] [--poll 300]
    disk_budget.py release --ledger DIR --chunk NAME --kept-bytes K
    disk_budget.py report  --ledger DIR --budget B [--kept-cap C] [--failed-dir D] [--chunks-root R]
    disk_budget.py move    --ledger DIR --chunks-root R --dest LONG_TERM_DIR

Two caps. --budget holds transient data only (downloads, BAMs, reference cache, temporary files
under the chunk): the reservations of running chunks. --kept-cap holds what stays: the outputs and
slices of finished chunks (their kept bytes) plus the failed-sample folder. A chunk waits while its
reservation does not fit under --budget, or while the kept data is at or over --kept-cap; ``move``
frees kept data by moving finished chunks to the long-term location.

A chunk reserves its whole estimated peak (reads, BAMs, cache, slices, outputs) before its first
download, and gives it back at its end, keeping a claim for what stays on scratch (its outputs and
slices). Reserving per chunk, not per sample, keeps chunks from deadlocking: a chunk frees disk only
when it ends, so chunks holding part of their downloads could wait on each other for ever.

``reserve`` waits (checking every --poll seconds) and exits 2 when N alone exceeds --budget. A mkdir
lock in the ledger makes check-and-reserve atomic across chunks; a lock older than 10 minutes is
taken as left by a killed job. A chunk that dies keeps its reservation, since its files are still on
disk.

``move`` copies each finished chunk (kept bytes recorded, not yet moved) to <dest>/<chunk> with
rsync, checks the copy (a second rsync --checksum pass must find nothing to transfer), deletes the
chunk on scratch, sets its kept bytes to 0 and records the move in <ledger>/moved/<chunk>.

``report`` prints the ledger and, with --chunks-root, the peak of the summed disk_usage.tsv samples
that scripts/run_chunk.sh writes (per category: downloads, bams, cache, slices, outputs; plus the
failed folder), against the budget.
"""

from __future__ import annotations

import argparse
import csv
import glob
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

STALE_LOCK = 600


def folder_bytes(path: str | None) -> int:
    if not path or not Path(path).exists():
        return 0
    return sum(f.stat().st_size for f in Path(path).rglob("*") if f.is_file())


def total(folder: Path) -> int:
    return sum(int(f.read_text() or 0) for f in folder.glob("*")) if folder.exists() else 0


def lock(ledger: Path) -> Path:
    path = ledger / "lock"
    while True:
        try:
            path.mkdir()
            return path
        except FileExistsError:
            if time.time() - path.stat().st_mtime > STALE_LOCK:
                path.rmdir()
            else:
                time.sleep(2)


def reserve(args) -> int:
    ledger = Path(args.ledger)
    for sub in ("reserved", "kept"):
        (ledger / sub).mkdir(parents=True, exist_ok=True)
    if args.bytes > args.budget:
        print(f"{args.chunk}: needs {args.bytes / 1e9:.0f} GB of transient space, more than the whole budget "
              f"of {args.budget / 1e9:.0f} GB", file=sys.stderr)
        return 2
    waited = False
    while True:
        held = lock(ledger)
        try:
            mine = ledger / "reserved" / args.chunk
            reserved = total(ledger / "reserved") - (int(mine.read_text() or 0) if mine.exists() else 0)
            kept = total(ledger / "kept") + folder_bytes(args.failed_dir)
            kept_ok = args.kept_cap is None or kept < args.kept_cap
            if reserved + args.bytes <= args.budget and kept_ok:
                mine.write_text(str(args.bytes))
                print(f"{args.chunk}: reserved {args.bytes / 1e9:.0f} GB (transient in use {reserved / 1e9:.0f} of "
                      f"{args.budget / 1e9:.0f} GB; kept {kept / 1e9:.0f} GB)")
                return 0
        finally:
            held.rmdir()
        if not waited:
            why = "transient budget full" if kept_ok else f"kept data {kept / 1e9:.0f} GB at its cap; move finished chunks"
            print(f"{args.chunk}: waiting for {args.bytes / 1e9:.0f} GB ({why}; reserved {reserved / 1e9:.0f} GB)")
            waited = True
        time.sleep(args.poll)


def release(args) -> int:
    ledger = Path(args.ledger)
    held = lock(ledger)
    try:
        (ledger / "kept").mkdir(parents=True, exist_ok=True)
        (ledger / "kept" / args.chunk).write_text(str(args.kept_bytes))
        (ledger / "reserved" / args.chunk).unlink(missing_ok=True)
    finally:
        held.rmdir()
    print(f"{args.chunk}: released its reservation; keeps {args.kept_bytes / 1e9:.1f} GB on scratch")
    return 0


def report(args) -> int:
    ledger = Path(args.ledger)
    reserved, kept, failed = total(ledger / "reserved"), total(ledger / "kept"), folder_bytes(args.failed_dir)
    cap = f"{args.kept_cap / 1e9:.0f} GB" if args.kept_cap is not None else "none"
    print(f"transient: reserved {reserved / 1e9:.1f} GB by {len(list((ledger / 'reserved').glob('*')))} running chunks "
          f"of {args.budget / 1e9:.0f} GB; kept: {kept / 1e9:.1f} GB by finished chunks on scratch "
          f"({len(list((ledger / 'moved').glob('*')))} moved) + failed folder {failed / 1e9:.1f} GB, cap {cap}")
    if args.chunks_root:
        # each chunk's latest sample in every 10-minute bucket, summed over chunks
        buckets = defaultdict(dict)
        for path in glob.glob(f"{args.chunks_root}/**/disk_usage.tsv", recursive=True):
            for row in csv.DictReader(open(path), delimiter="\t"):
                buckets[int(row["epoch"]) // 600][path] = row
        cats = ["downloads", "bams", "cache", "slices", "outputs", "local_tmp"]
        peak, peak_cat = (0, None), {c: 0 for c in cats}
        for bucket, rows in sorted(buckets.items()):
            sums = {c: sum(int(r[c]) for r in rows.values()) for c in cats}
            scratch = sum(v for c, v in sums.items() if c in ("downloads", "bams", "cache"))
            if peak[1] is None or scratch > peak[0]:
                peak = (scratch, bucket)
            for c in cats:
                peak_cat[c] = max(peak_cat[c], sums[c])
        if peak[1] is not None:
            print(f"peak transient scratch use (downloads, BAMs, cache) {peak[0] / 1e9:.1f} GB at "
                  f"{time.strftime('%Y-%m-%d %H:%M', time.localtime(peak[1] * 600))} ({100 * peak[0] / args.budget:.0f}% of the budget)")
            print("peak by category (GB): " + ", ".join(f"{c} {v / 1e9:.1f}" for c, v in peak_cat.items()))
    return 0


def move(args) -> int:
    ledger, dest = Path(args.ledger), Path(args.dest)
    (ledger / "moved").mkdir(parents=True, exist_ok=True)
    moved = failed = 0
    for claim in sorted((ledger / "kept").glob("*")):
        chunk = claim.name
        source = Path(args.chunks_root) / chunk
        if int(claim.read_text() or 0) == 0 or (ledger / "moved" / chunk).exists() or not source.is_dir():
            continue
        target = dest / chunk
        target.mkdir(parents=True, exist_ok=True)
        copy = subprocess.run(["rsync", "-a", f"{source}/", f"{target}/"], capture_output=True, text=True)
        check = subprocess.run(["rsync", "-a", "--checksum", "--dry-run", "--itemize-changes", f"{source}/", f"{target}/"],
                               capture_output=True, text=True)
        if copy.returncode != 0 or check.returncode != 0 or check.stdout.strip():
            print(f"{chunk}: copy to {target} not verified; left on scratch: {(copy.stderr or check.stdout)[:300]}",
                  file=sys.stderr)
            failed += 1
            continue
        shutil.rmtree(source)
        held = lock(ledger)
        try:
            claim.write_text("0")
            (ledger / "moved" / chunk).write_text(f"{target}\t{time.strftime('%Y-%m-%dT%H:%M:%S')}\n")
        finally:
            held.rmdir()
        moved += 1
        print(f"{chunk}: moved to {target}")
    print(f"moved {moved} chunks, {failed} left on scratch")
    return 1 if failed else 0


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("reserve", "release", "report", "move"):
        p = sub.add_parser(name)
        p.add_argument("--ledger", required=True)
        if name in ("reserve", "release"):
            p.add_argument("--chunk", required=True)
        if name in ("reserve", "report"):
            p.add_argument("--budget", type=float, required=True, help="transient bytes")
            p.add_argument("--kept-cap", type=float, help="bytes kept on scratch by finished chunks and the failed folder")
            p.add_argument("--failed-dir")
    sub.choices["reserve"].add_argument("--bytes", type=float, required=True)
    sub.choices["reserve"].add_argument("--poll", type=int, default=300)
    sub.choices["release"].add_argument("--kept-bytes", type=float, required=True)
    sub.choices["report"].add_argument("--chunks-root")
    sub.choices["move"].add_argument("--chunks-root", required=True)
    sub.choices["move"].add_argument("--dest", required=True, help="the long-term location")
    args = parser.parse_args()
    for key in ("bytes", "budget", "kept_bytes", "kept_cap"):
        if getattr(args, key, None) is not None:
            setattr(args, key, int(getattr(args, key)))
    sys.exit({"reserve": reserve, "release": release, "report": report, "move": move}[args.command](args))


if __name__ == "__main__":
    main()
