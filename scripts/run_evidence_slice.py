#!/usr/bin/env python3
"""Write each sample's evidence slice (see cycle/evidence_slice.py) after the partial-circle step.

Usage:
    python scripts/run_evidence_slice.py --sample-list samples.tsv --fastq-dir sra_downloads \
        --align-dir alignments --sniffles-dir sniffles_output --circle-dir circle_output \
        --partial-dir partial_circle_output --out-dir evidence_slices [--parallel 8]

Writes <out-dir>/<sample>/ and evidence_slices.tsv (one row of counts per sample). A sample
without a genome BAM or a Sniffles VCF is reported and skipped; exits 1 if any sample failed.
"""

from __future__ import annotations

import argparse
import csv
import logging
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from cycle.evidence_slice import make_slice
from cycle.provenance import write_provenance
from cycle.utils import find_fastq

logger = logging.getLogger(__name__)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("--sample-list", "--fastq-dir", "--align-dir", "--sniffles-dir", "--circle-dir", "--partial-dir",
                 "--out-dir"):
        parser.add_argument(name, required=True)
    parser.add_argument("--parallel", type=int, default=1)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(name)s: %(message)s")
    out = Path(args.out_dir)
    write_provenance([out], "evidence_slice", vars(args))

    with open(args.sample_list, newline="") as handle:
        samples = [row["srr_accession"] for row in csv.DictReader(handle, delimiter="\t")]
    jobs, failed = {}, []
    with ProcessPoolExecutor(max_workers=args.parallel) as pool:
        for sid in samples:
            bam = Path(args.align_dir) / f"{sid}.sorted.bam"
            vcf = Path(args.sniffles_dir) / sid / f"{sid}.vcf"
            try:
                fastq = find_fastq(Path(args.fastq_dir), sid)
            except ValueError as exc:
                fastq = None
                logger.warning(f"{sid}: {exc}")
            if not (fastq and bam.exists() and vcf.exists()):
                logger.warning(f"{sid}: no FASTQ, genome BAM or VCF; no slice")
                continue
            element_bams = [p for p in (Path(args.circle_dir) / sid / f"{sid}.circle.sorted.bam",
                                        Path(args.partial_dir) / sid / f"{sid}.partial.nsorted.bam") if p.exists()]
            table = Path(args.sniffles_dir) / sid / f"{sid}.table.txt"
            jobs[pool.submit(make_slice, sid, fastq, bam, vcf, table, element_bams, out / sid)] = sid
        rows = []
        for future in as_completed(jobs):
            try:
                rows.append(future.result())
            except Exception as exc:
                logger.error(f"Evidence slice failed for {jobs[future]}: {exc}")
                failed.append(jobs[future])
    if rows:
        with open(out / "evidence_slices.tsv", "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(sorted(rows, key=lambda r: r["sample_id"]))
    logger.info(f"Evidence slices: {len(rows)} written, {len(failed)} failed")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
