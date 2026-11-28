#!/usr/bin/env python3
"""Run-wide disk budget on scratch: chunks reserve their peak before downloading, and wait.

Usage:
    disk_budget.py reserve --ledger DIR --chunk NAME --bytes N --budget B [--failed-dir D] [--poll 300]
    disk_budget.py release --ledger DIR --chunk NAME --kept-bytes K
    disk_budget.py report  --ledger DIR --budget B [--failed-dir D] [--chunks-root R]

A chunk reserves its whole estimated peak (reads, BAMs, cache, slices, outputs) before its first
download, and gives it back at its end, keeping a claim for what stays on scratch (its outputs and
slices). Reserving per chunk, not per sample, keeps chunks from deadlocking: a chunk frees disk only
when it ends, so chunks holding part of their downloads could wait on each other for ever.

Used = reservations of running chunks + kept bytes of finished chunks + the failed-sample folder.
``reserve`` waits (checking every --poll seconds) while used + N > budget, and exits 2 when N can
never fit (more than the budget minus what finished chunks keep). A mkdir lock in the ledger makes
check-and-reserve atomic across chunks; a lock older than 10 minutes is taken as left by a killed job.
A chunk that dies keeps its reservation, since its files are still on disk.

``report`` prints the ledger and, with --chunks-root, the peak of the summed disk_usage.tsv samples
that scripts/run_chunk.sh writes (per category: downloads, bams, cache, slices, outputs; plus the
failed folder), against the budget.
"""

from __future__ import annotations

import argparse
import csv
import glob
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
    waited = False
    while True:
        held = lock(ledger)
        try:
            reserved = total(ledger / "reserved") - int((ledger / "reserved" / args.chunk).read_text() or 0) \
                if (ledger / "reserved" / args.chunk).exists() else total(ledger / "reserved")
            kept, failed = total(ledger / "kept"), folder_bytes(args.failed_dir)
            if args.bytes > args.budget - kept - failed:
                print(f"{args.chunk}: needs {args.bytes / 1e9:.0f} GB, but only {(args.budget - kept - failed) / 1e9:.0f} GB "
                      "of the budget is not kept by finished chunks", file=sys.stderr)
                return 2
            if reserved + kept + failed + args.bytes <= args.budget:
                (ledger / "reserved" / args.chunk).write_text(str(args.bytes))
                print(f"{args.chunk}: reserved {args.bytes / 1e9:.0f} GB (in use {(reserved + kept + failed) / 1e9:.0f} GB "
                      f"of {args.budget / 1e9:.0f} GB)")
                return 0
        finally:
            held.rmdir()
        if not waited:
            print(f"{args.chunk}: waiting for {args.bytes / 1e9:.0f} GB "
                  f"(reserved {reserved / 1e9:.0f}, kept {kept / 1e9:.0f}, failed {failed / 1e9:.0f} of {args.budget / 1e9:.0f} GB)")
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
    print(f"ledger: reserved {reserved / 1e9:.1f} GB by {len(list((ledger / 'reserved').glob('*')))} running chunks, "
          f"kept {kept / 1e9:.1f} GB by {len(list((ledger / 'kept').glob('*')))} finished chunks, failed folder "
          f"{failed / 1e9:.1f} GB; budget {args.budget / 1e9:.0f} GB")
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
            scratch = sum(v for c, v in sums.items() if c != "local_tmp")
            peak = max(peak, (scratch, bucket))
            for c in cats:
                peak_cat[c] = max(peak_cat[c], sums[c])
        if peak[1] is not None:
            print(f"peak scratch use {peak[0] / 1e9:.1f} GB at {time.strftime('%Y-%m-%d %H:%M', time.localtime(peak[1] * 600))} "
                  f"({100 * peak[0] / args.budget:.0f}% of the budget, plus the failed folder)")
            print("peak by category (GB): " + ", ".join(f"{c} {v / 1e9:.1f}" for c, v in peak_cat.items()))
    return 0


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("reserve", "release", "report"):
        p = sub.add_parser(name)
        p.add_argument("--ledger", required=True)
        if name != "report":
            p.add_argument("--chunk", required=True)
        if name in ("reserve", "report"):
            p.add_argument("--budget", type=float, required=True, help="bytes")
            p.add_argument("--failed-dir")
    sub.choices["reserve"].add_argument("--bytes", type=float, required=True)
    sub.choices["reserve"].add_argument("--poll", type=int, default=300)
    sub.choices["release"].add_argument("--kept-bytes", type=float, required=True)
    sub.choices["report"].add_argument("--chunks-root")
    args = parser.parse_args()
    for key in ("bytes", "budget", "kept_bytes"):
        if hasattr(args, key):
            setattr(args, key, int(getattr(args, key)))
    sys.exit({"reserve": reserve, "release": release, "report": report}[args.command](args))


if __name__ == "__main__":
    main()
