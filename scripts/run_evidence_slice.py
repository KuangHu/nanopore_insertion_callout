#!/usr/bin/env python3
"""Write each sample's evidence slice (see cycle/evidence_slice.py) after the partial-circle step.

Usage:
    python scripts/run_evidence_slice.py --sample-list samples.tsv --fastq-dir sra_downloads \
        --align-dir alignments --sniffles-dir sniffles_output --circle-dir circle_output \
        --partial-dir partial_circle_output --formatter-dir is_formatter_output --out-dir evidence_slices \
        [--cap 50] [--bin-qualities] [--parallel 8]

Writes <out-dir>/<sample>/ and evidence_slices.tsv (one row per sample). A sample's slice is
done only when its CRAM gave back exactly the kept reads; then <sample>/SLICE_OK holds the CRAM
md5, which scripts/delete_sample_reads.py checks before deleting anything, and the sample's
records carry their full-depth counts (``full_depth_counts``, ``counts_basis`` full depth; see
cycle/evidence_slice.py), taken from the full data. A sample without a
genome BAM, reference or VCF, or whose slice failed, is listed in slice_failed.tsv and the script
exits 1.
"""

from __future__ import annotations

import argparse
import csv
import logging
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from cycle.evidence_slice import attach_counts, make_slice
from cycle.provenance import write_provenance
from cycle.utils import find_fastq

logger = logging.getLogger(__name__)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("--sample-list", "--fastq-dir", "--align-dir", "--sniffles-dir", "--circle-dir", "--partial-dir",
                 "--formatter-dir", "--out-dir"):
        parser.add_argument(name, required=True)
    parser.add_argument("--cap", type=int, default=None,
                        help="at most this many non-junction reads per call window and per element")
    parser.add_argument("--bin-qualities", action="store_true", help="bin nanopore qualities (QUAL_BINS)")
    parser.add_argument("--parallel", type=int, default=1)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(name)s: %(message)s")
    out = Path(args.out_dir)
    write_provenance([out], "evidence_slice", vars(args))

    with open(args.sample_list, newline="") as handle:
        samples = [row["srr_accession"] for row in csv.DictReader(handle, delimiter="\t")]
    # The align step writes alignment_status.tsv only when it aligned a sample; without it every sample lacks inputs
    status = Path(args.align_dir) / "alignment_status.tsv"
    reference = {}
    if status.exists():
        with open(status, newline="") as handle:
            reference = {row["sample_id"]: row["reference"] for row in csv.DictReader(handle, delimiter="\t")}
    else:
        logger.warning(f"{status} not found: no sample of this list was aligned")
    jobs, failed = {}, []
    with ProcessPoolExecutor(max_workers=args.parallel) as pool:
        for sid in samples:
            bam = Path(args.align_dir) / f"{sid}.sorted.bam"
            vcf = Path(args.sniffles_dir) / sid / f"{sid}.vcf"
            ref = Path(reference.get(sid) or "/nonexistent")
            try:
                fastq = find_fastq(Path(args.fastq_dir), sid)
            except ValueError as exc:
                fastq = None
                logger.warning(f"{sid}: {exc}")
            if not (fastq and bam.exists() and vcf.exists() and ref.exists()):
                logger.error(f"{sid}: no FASTQ, genome BAM, reference or VCF; no slice")
                failed.append((sid, "inputs missing"))
                continue
            (out / sid / "SLICE_OK").unlink(missing_ok=True)
            jobs[pool.submit(make_slice, sid, fastq, bam, ref, vcf, Path(args.sniffles_dir) / sid / f"{sid}.table.txt",
                             Path(args.circle_dir) / sid, Path(args.partial_dir) / sid, out / sid,
                             args.cap, args.bin_qualities,
                             Path(args.formatter_dir) / sid / f"{sid}_is_records_guide.json")] = sid
        rows = []
        for future in as_completed(jobs):
            sid = jobs[future]
            try:
                info = future.result()
                attach_counts(Path(args.formatter_dir) / sid, out / sid, sid, {"source": "full_depth"})
            except Exception as exc:
                logger.error(f"Evidence slice failed for {sid}: {exc}")
                failed.append((sid, str(exc)[:300]))
                continue
            (out / sid / "SLICE_OK").write_text(info["cram_md5"] + "\n")
            rows.append({k: v for k, v in info.items() if not isinstance(v, dict)})
    if rows:
        with open(out / "evidence_slices.tsv", "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(sorted(rows, key=lambda r: r["sample_id"]))
    with open(out / "slice_failed.tsv", "w") as handle:
        handle.write("sample_id\treason\n" + "".join(f"{sid}\t{why}\n" for sid, why in failed))
    logger.info(f"Evidence slices: {len(rows)} written, {len(failed)} failed")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
