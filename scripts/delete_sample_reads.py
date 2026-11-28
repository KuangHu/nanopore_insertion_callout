#!/usr/bin/env python3
"""Delete a sample's reads and BAMs once its evidence slice is safely written.

Usage:
    python scripts/delete_sample_reads.py --sample-list samples.tsv --slice-dir evidence_slices \
        --fastq-dir sra_downloads --align-dir alignments --circle-dir circle_output \
        --partial-dir partial_circle_output [--dry-run]

For each sample, nothing is deleted unless <slice-dir>/<sample>/SLICE_OK exists, the CRAM's md5
equals the one recorded there, and the CRAM still gives the number of reads recorded when it was
written (samtools view -c, primary and unmapped records). Then the sample's FASTQ and SRA files,
genome BAM, circle BAM and partial-circle BAM (with indexes) are removed. Every decision is
appended to <slice-dir>/deletion_log.tsv. Exits 1 if any sample was not deletable.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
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
    parser.add_argument("--dry-run", action="store_true", help="report what would be deleted, delete nothing")
    args = parser.parse_args()
    with open(args.sample_list, newline="") as handle:
        samples = [row["srr_accession"] for row in csv.DictReader(handle, delimiter="\t")]

    log = Path(args.slice_dir) / "deletion_log.tsv"
    new_log = not log.exists()
    refused = 0
    with open(log, "a") as handle:
        if new_log:
            handle.write("time_utc\tsample\taction\tdetail\n")
        for sample in samples:
            now = datetime.now(timezone.utc).isoformat(timespec="seconds")
            reason = check(sample, Path(args.slice_dir) / sample)
            if reason:
                refused += 1
                handle.write(f"{now}\t{sample}\tkept\t{reason}\n")
                continue
            targets = sorted(Path(args.fastq_dir).glob(f"{sample}[._]*")) + \
                [p for p in Path(args.fastq_dir).glob(f"{sample}") if p.is_dir()]
            for directory, pattern in ((args.align_dir, f"{sample}.sorted.bam*"), (args.align_dir, f"{sample}.longest_subread*"),
                                       (Path(args.circle_dir) / sample, f"{sample}.circle.sorted.bam*"),
                                       (Path(args.partial_dir) / sample, f"{sample}.partial.nsorted.bam*")):
                targets += sorted(Path(directory).glob(pattern))
            for target in targets:
                if not args.dry_run:
                    if target.is_dir():
                        for child in sorted(target.rglob("*"), reverse=True):
                            child.unlink() if child.is_file() else child.rmdir()
                        target.rmdir()
                    else:
                        target.unlink()
                handle.write(f"{now}\t{sample}\t{'would_delete' if args.dry_run else 'deleted'}\t{target}\n")
    print(f"{len(samples) - refused} samples cleared, {refused} kept (see {log})")
    if refused:
        sys.exit(1)


if __name__ == "__main__":
    main()
