#!/usr/bin/env python3
"""Delete a sample's reads and BAMs once its evidence slice is safely written.

Usage:
    python scripts/delete_sample_reads.py --sample-list samples.tsv --slice-dir evidence_slices \
        --fastq-dir sra_downloads --align-dir alignments --circle-dir circle_output \
        --partial-dir partial_circle_output [--status sample_status.tsv --keep-failed-dir DIR \
        --keep-failed-n 5] [--dry-run]

The large files of a sample are its FASTQ and SRA files, genome BAM, circle BAM and partial-circle
BAM (with indexes). What happens to them depends on the chunk gate's status (scripts/chunk_status.py):

  done      deleted only when <slice-dir>/<sample>/SLICE_OK exists, the CRAM's md5 equals the one
            recorded there, and the CRAM still gives the number of reads recorded when it was written
            (samtools view -c, primary and unmapped records); otherwise kept
  failed    a circle or partial-circle mapping stopped at its time limit (reason "mapping time: ...")
            still has its slice: handled as done. Other failures: the first --keep-failed-n of each
            step across the run keep everything: the large files move to
            <keep-failed-dir>/<step>/<sample>/ (the slot is taken with an atomic mkdir, so concurrent
            chunks never take more than N). Later failures lose the large files; logs, the status
            table and the small outputs stay.
  excluded  (short reads) the reads are deleted
  no status (or no --status given) treated as done

Every decision is appended to <slice-dir>/deletion_log.tsv. Exits 1 if a done sample was kept.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path


def check(sample: str, slice_dir: Path) -> str:
    """Empty string when the slice can stand in for the reads, else the reason it cannot."""
    ok, cram, info = slice_dir / "SLICE_OK", slice_dir / f"{sample}.evidence.cram", slice_dir / f"{sample}.evidence.json"
    if not (ok.exists() and cram.exists() and info.exists()):
        return "no finished slice"
    if hashlib.md5(cram.read_bytes()).hexdigest() != ok.read_text().strip():
        return "CRAM md5 differs from SLICE_OK"
    count = subprocess.run(["samtools", "view", "-c", "-F", "0x900", str(cram)], capture_output=True, text=True)
    expected = json.loads(info.read_text())["n_records_kept"]
    if count.returncode != 0 or int(count.stdout.strip() or -1) != expected:
        return f"CRAM read count {count.stdout.strip()} != {expected}"
    return ""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("--sample-list", "--slice-dir", "--fastq-dir", "--align-dir", "--circle-dir", "--partial-dir"):
        parser.add_argument(name, required=True)
    parser.add_argument("--status", help="sample_status.tsv from scripts/chunk_status.py")
    parser.add_argument("--keep-failed-dir", help="run-wide folder holding the data of the first failures of each step")
    parser.add_argument("--keep-failed-n", type=int, default=5, help="failures kept in full per step, run-wide")
    parser.add_argument("--dry-run", action="store_true", help="report what would be deleted, delete nothing")
    args = parser.parse_args()
    with open(args.sample_list, newline="") as handle:
        samples = [row["srr_accession"] for row in csv.DictReader(handle, delimiter="\t")]

    status = {}
    if args.status:
        with open(args.status, newline="") as handle:
            status = {row["sample_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    log = Path(args.slice_dir) / "deletion_log.tsv"
    new_log = not log.exists()
    refused = 0
    with open(log, "a") as handle:
        if new_log:
            handle.write("time_utc\tsample\taction\tdetail\n")
        for sample in samples:
            now = datetime.now(timezone.utc).isoformat(timespec="seconds")
            targets = sorted(Path(args.fastq_dir).glob(f"{sample}[._]*")) + \
                [p for p in Path(args.fastq_dir).glob(f"{sample}") if p.is_dir()]
            for directory, pattern in ((args.align_dir, f"{sample}.sorted.bam*"), (args.align_dir, f"{sample}.one_per_zmw*"),
                                       (Path(args.circle_dir) / sample, f"{sample}.circle.sorted.bam*"),
                                       (Path(args.partial_dir) / sample, f"{sample}.partial.nsorted.bam*")):
                targets += sorted(Path(directory).glob(pattern))
            state = status.get(sample, {"status": "done"})
            if state["status"] == "done" or (state["status"] == "failed"
                                             and (state.get("reason") or "").startswith("mapping time")):
                reason = check(sample, Path(args.slice_dir) / sample)
                if reason:
                    refused += 1
                    handle.write(f"{now}\t{sample}\tkept\t{reason}\n")
                    continue
            elif state["status"] == "failed":
                step = state.get("failed_step") or "unknown"
                slot = Path(args.keep_failed_dir) / step / sample if args.keep_failed_dir else None
                if slot and not args.dry_run and len(list(slot.parent.glob("*"))) < args.keep_failed_n:
                    slot.parent.mkdir(parents=True, exist_ok=True)
                    try:
                        slot.mkdir()  # atomic: a slot taken by another chunk raises
                    except FileExistsError:
                        slot = None
                    else:
                        if len(list(slot.parent.glob("*"))) > args.keep_failed_n:  # lost a race for the last slot
                            slot.rmdir()
                            slot = None
                else:
                    slot = None
                if slot:
                    for target in targets:
                        shutil.move(str(target), str(slot / target.name))
                        handle.write(f"{now}\t{sample}\tkept_failed\t{slot / target.name}\n")
                    continue
            elif state["status"] != "excluded":
                handle.write(f"{now}\t{sample}\tkept\tstatus {state['status']}\n")
                continue
            for target in targets:
                if not args.dry_run:
                    if target.is_dir():
                        shutil.rmtree(target)
                    else:
                        target.unlink()
                handle.write(f"{now}\t{sample}\t{'would_delete' if args.dry_run else 'deleted'}\t{target}\n")
    print(f"{len(samples) - refused} samples handled, {refused} done samples kept for want of a checked slice (see {log})")
    if refused:
        sys.exit(1)


if __name__ == "__main__":
    main()
