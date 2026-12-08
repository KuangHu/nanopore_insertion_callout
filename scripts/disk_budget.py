#!/usr/bin/env python3
"""Run-wide disk budget on scratch: chunks reserve their peak before downloading, and wait.

Usage:
    disk_budget.py estimate --samples TSV [--scale S]
    disk_budget.py reserve --ledger DIR --chunk NAME --bytes N --budget B [--kept-cap C] [--failed-dir D] [--poll 300]
    disk_budget.py topup   --ledger DIR --chunk NAME --bytes N --budget B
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

``estimate`` prints a chunk's peak from its sample table: CHUNK_FIXED plus, per run, its bases times
BYTES_PER_BASE of its platform (a platform not listed takes the largest factor). The bases are the
downloaded ones (fastq_bases of download_status.tsv) where known, else the metadata's (total_bases;
none counts 0). The factors are the largest bytes per base measured at the peak of 306 chunks of stage 1
and tier 1a (peak less reference cache, over metadata bases), plus 10%; the fixed part covers the
reference cache (0.7 GB at most). Until v1.0.7 every run took 3.2 bytes per base and the fixed part
was 5 GB: 147 of 302 chunks went over their reservation.

``estimate --scale S`` multiplies the per-run part by S (the fixed part stays): the reservation of a chunk
whose reads and genome BAMs are on node-local disk, so that only the reference cache, the circle and
partial-circle BAMs, the slices and the outputs are on scratch. run_chunk.sh passes DISK_RESERVE_SCALE.
Without --scale (S = 1) the estimate is the same, to the byte, as without the option.

``reserve`` waits (checking every --poll seconds) and exits 2 when N alone exceeds --budget. A chunk
that dies keeps its reservation, since its files are still on disk.

``topup`` raises a chunk's reservation to N when N is larger (after the download, when the metadata
understated the bases: three chunks of tier 1a, one with no bases in its metadata for most runs). It
never waits, since the reads are on disk already and a chunk waiting with its reads could wait on
another for ever; the reservations may then add up to more than --budget, and new chunks wait until
they fit again. It never lowers a reservation.

The ledger lock makes check-and-reserve atomic across chunks. It is a directory (mkdir is atomic)
holding a folder named by its owner's token and a heartbeat file the owner rewrites every HEARTBEAT
seconds. It is held only to read and write the ledger: the walk of the failed folder happens before it
is taken. A waiter takes the lock as left by a killed job only when its owner and heartbeat have stayed
the same for STALE_LOCK seconds of the waiter's own polls, and a poll that itself took longer than
SLOW_POLL seconds (a stalled filesystem, when the owner could not beat either) starts that count again.
Breaking a stale lock and letting go of one's own both start by removing the owner's token folder
(rmdir): atomic, so of several waiters one wins, and nobody removes a lock another owner took since.
Filesystem errors in lock and ledger operations are retried, never raised. (Until v1.0.6 a lock older
than 10 minutes was broken outright and released with rmdir: in tier 1a a 16-minute scratch stall made
a live lock look stale, waiters broke it, and four chunks stopped with FileNotFoundError before they
started.) Run one version of this script per ledger: older versions treat the lock differently.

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
import os
import shutil
import socket
import subprocess
import sys
import threading
import time
import uuid
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path

STALE_LOCK = 600  # seconds an owner's heartbeat may stay the same before its lock is taken as left by a killed job
HEARTBEAT = 15    # seconds between an owner's heartbeats
SLOW_POLL = 60    # a waiter's poll that took longer than this saw a stalled filesystem
RETRY = 10        # seconds between attempts of a filesystem operation that failed
LOCK_POLL = 2     # seconds between a waiter's looks at the lock

# Scratch bytes per base of input at a chunk's peak, by platform (largest measured + 10%; see estimate)
BYTES_PER_BASE = {"ONT": 4.6, "PacBio_RS": 3.1, "PacBio_Sequel": 3.6, "PacBio_SequelII_Revio": 3.6}
CHUNK_FIXED = 2_000_000_000  # reference genomes and indexes
# A run downsampled at its download (sample table downsample_bases below its bases; v1.0.15): its .sra (or ENA FASTQ)
# while it is streamed into the sampler, per base of the whole run, plus the usual factor on the target bases kept.
# Measured 2026-12-08 on three runs: .sra 0.19-0.88 bytes per base (ONT 0.88, Sequel II 0.74 and 0.19), and while
# fasterq-dump streamed, its temporary files added up to about the .sra's size again: 2 bytes per base
DOWNSAMPLE_FILE_BYTES_PER_BASE = 2.0


def platform_group(platform: str, instrument: str) -> str:
    if platform == "OXFORD_NANOPORE":
        return "ONT"
    if instrument in ("PacBio RS", "PacBio RS II"):
        return "PacBio_RS"
    if instrument == "Sequel":
        return "PacBio_Sequel"
    if instrument.startswith(("Sequel II", "Revio")):
        return "PacBio_SequelII_Revio"
    return "other"


def estimate(args) -> int:
    scale = getattr(args, "scale", 1.0)  # callers that import this module pass only samples
    need = CHUNK_FIXED
    with open(args.samples) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            bases = float(row.get("fastq_bases") or row.get("total_bases") or 0)
            factor = BYTES_PER_BASE.get(platform_group(row.get("platform", ""), row.get("instrument", "")),
                                        max(BYTES_PER_BASE.values()))
            target = float(row.get("downsample_bases") or 0)
            if 0 < target < bases:  # after the download its fastq_bases are the subsample's: the usual estimate
                need += scale * (DOWNSAMPLE_FILE_BYTES_PER_BASE * bases + factor * target)
                continue
            need += scale * factor * bases  # (1.0 * factor) * bases == factor * bases: unchanged without --scale
    print(round(need))
    return 0


def retry(operation, *args):
    """operation(*args), attempted until it does not raise OSError: a stalled or flaky filesystem is waited
    out, never raised."""
    while True:
        try:
            return operation(*args)
        except OSError as exc:
            print(f"disk ledger: {getattr(operation, '__name__', 'operation')} failed ({exc}); trying again in {RETRY} s",
                  file=sys.stderr)
            time.sleep(RETRY)


def lock_state(path: Path) -> tuple[str, str] | None:
    """(owner, heartbeat) of the lock at path, None when there is no lock. The owner is the name of the token
    folder inside it ('' until the owner has made it), the heartbeat the content of its beat file ('' before
    the first beat). A read that fails gives a state never seen before, so it cannot count towards staleness."""
    try:
        names = os.listdir(path)
        owner = next((n for n in names if n != "beat"), "")
        beat = (path / "beat").read_text() if "beat" in names else ""
        return owner, beat
    except FileNotFoundError:
        return None if not os.path.lexists(path) else ("?", uuid.uuid4().hex)
    except OSError:
        return "?", uuid.uuid4().hex


def remove_lock(path: Path) -> None:
    """Remove a lock folder whose token folder is gone (again while a late heartbeat lands in it)."""
    while True:
        try:
            (path / "beat").unlink(missing_ok=True)
            os.rmdir(path)
            return
        except FileNotFoundError:
            return
        except OSError:
            time.sleep(1)


def break_lock(path: Path, seen: tuple[str, str]) -> None:
    """Remove a lock judged stale with state ``seen``. Removing the owner's token folder is the atomic step:
    of several waiters only one succeeds, and only while that owner still holds the lock."""
    try:
        os.rmdir(path / seen[0]) if seen[0] else os.rmdir(path)  # no token yet: only while still empty
    except OSError:
        return
    print(f"disk ledger: broke a lock left by {seen[0] or 'an owner that never wrote its token'}", file=sys.stderr)
    remove_lock(path)


@contextmanager
def ledger_lock(ledger: Path):
    """Hold the ledger lock for the body of a with block (see the module docstring)."""
    path = ledger / "lock"
    token = f"{socket.gethostname()}.{os.getpid()}.{uuid.uuid4().hex}"
    seen, since = None, time.monotonic()
    while True:
        start = time.monotonic()
        try:
            os.mkdir(path)
            break
        except FileExistsError:
            pass
        except OSError as exc:
            print(f"disk ledger: taking the lock failed ({exc}); trying again", file=sys.stderr)
        state = lock_state(path)
        now = time.monotonic()
        if state is None or state != seen or now - start > SLOW_POLL:
            seen, since = state, now  # changed, gone, or this poll was stalled: count again from here
        elif now - since > STALE_LOCK:
            break_lock(path, seen)
            seen, since = None, time.monotonic()
            continue
        time.sleep(LOCK_POLL)
    retry(lambda: (path / token).mkdir(exist_ok=True))
    stop = threading.Event()

    def beat():
        n = 0
        while not stop.wait(HEARTBEAT):
            n += 1
            try:
                (path / "beat").write_text(str(n))
            except OSError:
                pass  # the next beat tries again; a waiter does not count a stalled poll

    beater = threading.Thread(target=beat, daemon=True)
    beater.start()
    try:
        yield
    finally:
        stop.set()
        beater.join()
        while True:
            try:
                os.rmdir(path / token)  # fails when a waiter broke the lock
                remove_lock(path)
                break
            except FileNotFoundError:
                print("disk ledger: the lock was no longer this process's when it let go (broken by a waiter); "
                      "the ledger update may have overlapped another", file=sys.stderr)
                break
            except OSError as exc:
                print(f"disk ledger: letting the lock go failed ({exc}); trying again in {RETRY} s", file=sys.stderr)
                time.sleep(RETRY)


def folder_bytes(path: str | None) -> int:
    if not path or not Path(path).exists():
        return 0
    return sum(f.stat().st_size for f in Path(path).rglob("*") if f.is_file())


def total(folder: Path) -> int:
    return retry(lambda: sum(int(f.read_text() or 0) for f in folder.glob("*")) if folder.exists() else 0)


def reserve(args) -> int:
    ledger = Path(args.ledger)
    for sub in ("reserved", "kept"):
        retry(lambda: (ledger / sub).mkdir(parents=True, exist_ok=True))
    if args.bytes > args.budget:
        print(f"{args.chunk}: needs {args.bytes / 1e9:.0f} GB of transient space, more than the whole budget "
              f"of {args.budget / 1e9:.0f} GB", file=sys.stderr)
        return 2
    waited = False
    mine = ledger / "reserved" / args.chunk
    while True:
        failed = retry(folder_bytes, args.failed_dir)  # a walk of a folder: outside the lock
        with ledger_lock(ledger):
            reserved = total(ledger / "reserved") - retry(lambda: int(mine.read_text() or 0) if mine.exists() else 0)
            kept = total(ledger / "kept") + failed
            kept_ok = args.kept_cap is None or kept < args.kept_cap
            if reserved + args.bytes <= args.budget and kept_ok:
                retry(mine.write_text, str(args.bytes))
                print(f"{args.chunk}: reserved {args.bytes / 1e9:.0f} GB (transient in use {reserved / 1e9:.0f} of "
                      f"{args.budget / 1e9:.0f} GB; kept {kept / 1e9:.0f} GB)")
                return 0
        if not waited:
            why = "transient budget full" if kept_ok else f"kept data {kept / 1e9:.0f} GB at its cap; move finished chunks"
            print(f"{args.chunk}: waiting for {args.bytes / 1e9:.0f} GB ({why}; reserved {reserved / 1e9:.0f} GB)")
            waited = True
        time.sleep(args.poll)


def topup(args) -> int:
    ledger = Path(args.ledger)
    mine = ledger / "reserved" / args.chunk
    with ledger_lock(ledger):
        held = retry(lambda: int(mine.read_text() or 0) if mine.exists() else 0)
        if args.bytes > held:
            retry(mine.write_text, str(args.bytes))
        reserved = total(ledger / "reserved")
    if args.bytes > held:
        print(f"{args.chunk}: reservation raised from {held / 1e9:.0f} to {args.bytes / 1e9:.0f} GB after the download "
              f"(transient reserved {reserved / 1e9:.0f} of {args.budget / 1e9:.0f} GB)")
    else:
        print(f"{args.chunk}: reservation of {held / 1e9:.0f} GB covers the downloaded reads ({args.bytes / 1e9:.0f} GB)")
    return 0


def release(args) -> int:
    ledger = Path(args.ledger)
    retry(lambda: (ledger / "kept").mkdir(parents=True, exist_ok=True))
    with ledger_lock(ledger):
        retry((ledger / "kept" / args.chunk).write_text, str(args.kept_bytes))
        retry(lambda: (ledger / "reserved" / args.chunk).unlink(missing_ok=True))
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
        with ledger_lock(ledger):
            retry(claim.write_text, "0")
            retry((ledger / "moved" / chunk).write_text, f"{target}\t{time.strftime('%Y-%m-%dT%H:%M:%S')}\n")
        moved += 1
        print(f"{chunk}: moved to {target}")
    print(f"moved {moved} chunks, {failed} left on scratch")
    return 1 if failed else 0


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("estimate").add_argument("--samples", required=True, help="sample table or download_status.tsv")
    sub.choices["estimate"].add_argument("--scale", type=float, default=1.0,
                                         help="factor on the per-run part (reads and BAMs on node-local disk)")
    for name in ("reserve", "topup", "release", "report", "move"):
        p = sub.add_parser(name)
        p.add_argument("--ledger", required=True)
        if name in ("reserve", "topup", "release"):
            p.add_argument("--chunk", required=True)
        if name in ("reserve", "topup", "report"):
            p.add_argument("--budget", type=float, required=True, help="transient bytes")
        if name in ("reserve", "report"):
            p.add_argument("--kept-cap", type=float, help="bytes kept on scratch by finished chunks and the failed folder")
            p.add_argument("--failed-dir")
        if name in ("reserve", "topup"):
            p.add_argument("--bytes", type=float, required=True)
    sub.choices["reserve"].add_argument("--poll", type=int, default=300)
    sub.choices["release"].add_argument("--kept-bytes", type=float, required=True)
    sub.choices["report"].add_argument("--chunks-root")
    sub.choices["move"].add_argument("--chunks-root", required=True)
    sub.choices["move"].add_argument("--dest", required=True, help="the long-term location")
    args = parser.parse_args()
    for key in ("bytes", "budget", "kept_bytes", "kept_cap"):
        if getattr(args, key, None) is not None:
            setattr(args, key, int(getattr(args, key)))
    sys.exit({"estimate": estimate, "reserve": reserve, "topup": topup, "release": release, "report": report,
              "move": move}[args.command](args))


if __name__ == "__main__":
    main()
