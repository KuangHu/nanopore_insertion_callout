#!/usr/bin/env python3
"""End-to-end pipeline: metadata TSV -> IS element extraction.

Chains up to 9 stages:
  1. download  — fetch FASTQs via kingfisher
  2. resolve   — download one reference genome per organism via NCBI datasets
  3. index     — build minimap2 .mmi indices, one per reference and preset
  4. align     — minimap2 + samtools sort -> sorted BAM + .bai
  5. is_ref    — build IS element reference FASTA (for tldr only)
  6. tldr      — run tldr per sample (IS detection via reference library)
  6alt. sniffles — run Sniffles2 per sample (SV-based insertion detection, faster)
  7. circle    — detect IS circular intermediates via concatemer bait
  8. format    — extract IS elements + flanking regions via local assembly

Example (tldr-based):
    python scripts/run_pipeline.py --metadata batch.tsv --steps tldr circle --threads 44

Example (Sniffles2-based):
    python scripts/run_pipeline.py --metadata batch.tsv --steps sniffles circle --threads 44
"""

import argparse
import json
import logging
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd
import pysam
from cycle.download_manager import SRADownloader
from cycle.download_manager.config import FASTQ_TOOLS
from cycle.preprocess import ReferenceGenomeResolver, Aligner, ISReferenceBuilder, TldrRunner, SnifflesRunner
from cycle.preprocess.aligner import pick_preset
from cycle.preprocess.config import (
    DEFAULT_ALIGNMENT_DIR,
    DEFAULT_FASTQ_DIR,
    DEFAULT_IS_REFERENCE_DIR,
    DEFAULT_MINIMAP2_PRESET,
    DEFAULT_REFERENCE_DIR,
    DEFAULT_SORT_MEMORY,
    DEFAULT_THREADS,
    DEFAULT_TLDR_OUTPUT_DIR,
    DEFAULT_SNIFFLES_OUTPUT_DIR,
)
from cycle.circle_detect import CircleFinder
from cycle.circle_detect.config import (
    DEFAULT_CIRCLE_OUTPUT_DIR,
    DEFAULT_MIN_JUNCTION_OVERLAP,
)
from cycle.is_formatter import ISFormatter
from cycle.is_formatter.config import (
    DEFAULT_FLANK_SIZE,
    DEFAULT_FORMATTER_OUTPUT_DIR,
)
from cycle.provenance import write_provenance
from cycle.utils import find_fastq

ALL_STEPS = ["download", "resolve", "index", "align", "is_ref", "tldr", "sniffles", "circle", "format"]

logger = logging.getLogger(__name__)


def parse_args():
    parser = argparse.ArgumentParser(
        description="End-to-end pipeline: metadata TSV -> circle detection.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        "--metadata", required=True,
        help="Path to metadata TSV (must have 'srr_accession' and 'organism' columns).",
    )
    parser.add_argument(
        "--outdir", default=None,
        help="Root output directory.  When set, all subdirectories (fastqs, "
             "reference_genomes, alignments, ...) are placed under this path "
             "and the individual --*-dir flags are ignored.",
    )
    parser.add_argument(
        "--fastq-dir", default=DEFAULT_FASTQ_DIR,
        help=f"Directory for FASTQ downloads. Default: {DEFAULT_FASTQ_DIR}",
    )
    parser.add_argument(
        "--ref-dir", default=DEFAULT_REFERENCE_DIR,
        help=f"Directory for reference genomes. Default: {DEFAULT_REFERENCE_DIR}",
    )
    parser.add_argument(
        "--align-dir", default=DEFAULT_ALIGNMENT_DIR,
        help=f"Directory for BAM files. Default: {DEFAULT_ALIGNMENT_DIR}",
    )
    parser.add_argument(
        "--is-dir", default=DEFAULT_IS_REFERENCE_DIR,
        help=f"Directory for IS reference. Default: {DEFAULT_IS_REFERENCE_DIR}",
    )
    parser.add_argument(
        "--tldr-dir", default=DEFAULT_TLDR_OUTPUT_DIR,
        help=f"Directory for tldr output. Default: {DEFAULT_TLDR_OUTPUT_DIR}",
    )
    parser.add_argument(
        "--override-tsv", default=None,
        help="TSV with 'organism' and 'accession' columns for manual reference overrides.",
    )
    parser.add_argument(
        "--threads", type=int, default=DEFAULT_THREADS,
        help=f"Threads for minimap2/samtools. Default: {DEFAULT_THREADS}",
    )
    parser.add_argument(
        "--tldr-procs", type=int, default=8,
        help="Number of processes per tldr invocation. Default: 8",
    )
    parser.add_argument(
        "--parallel", type=int, default=1,
        help="Number of samples to process in parallel (used by all steps). Default: 1",
    )
    parser.add_argument(
        "--sniffles-dir", default=None,
        help=f"Directory for Sniffles2 output. Default: derived from --outdir or {DEFAULT_SNIFFLES_OUTPUT_DIR}",
    )
    parser.add_argument(
        "--preset", default=None,
        help=f"minimap2 preset for every sample. Default: chosen per sample, {DEFAULT_MINIMAP2_PRESET} for "
             "nanopore, map-hifi or map-pb for PacBio by read quality",
    )
    parser.add_argument(
        "--sort-memory", default=DEFAULT_SORT_MEMORY,
        help=f"Memory per samtools sort thread. Default: {DEFAULT_SORT_MEMORY}",
    )
    parser.add_argument(
        "--is-families", nargs="*", default=None,
        help="Restrict IS reference to these families (e.g. IS256 IS6 IS3).",
    )
    parser.add_argument(
        "--steps", nargs="+", default=ALL_STEPS, choices=ALL_STEPS,
        help=f"Pipeline steps to run. Default: all ({' '.join(ALL_STEPS)})",
    )
    parser.add_argument(
        "--download-limit", type=int, default=0,
        help="Max runs to download (0 = all). Default: 0",
    )
    parser.add_argument(
        "--circle-dir", default=DEFAULT_CIRCLE_OUTPUT_DIR,
        help=f"Directory for circle detection output. Default: {DEFAULT_CIRCLE_OUTPUT_DIR}",
    )
    parser.add_argument(
        "--min-overlap", type=int, default=DEFAULT_MIN_JUNCTION_OVERLAP,
        help=f"Min bp overlap on each side of junction. Default: {DEFAULT_MIN_JUNCTION_OVERLAP}",
    )
    parser.add_argument(
        "--formatter-dir", default=None,
        help=f"Directory for IS formatter output. Default: derived from --outdir or {DEFAULT_FORMATTER_OUTPUT_DIR}",
    )
    parser.add_argument(
        "--formatter-flank-size", type=int, default=DEFAULT_FLANK_SIZE,
        help=f"Flanking region size (bp) for IS extraction. Default: {DEFAULT_FLANK_SIZE}",
    )
    parser.add_argument(
        "--require-th", action="store_true",
        help="Format only IS elements with tail-head junction reads. By default "
             "every insertion gets a record.",
    )

    args = parser.parse_args()

    # When --outdir is set, derive all subdirectories from it
    # Explicit --formatter-dir takes precedence over --outdir derivation
    explicit_formatter_dir = args.formatter_dir
    if args.outdir:
        out = Path(args.outdir)
        args.fastq_dir = str(out / "sra_downloads")
        args.ref_dir = str(out / "reference_genomes")
        args.align_dir = str(out / "alignments")
        args.is_dir = str(out / "is_reference")
        args.tldr_dir = str(out / "tldr_output")
        args.sniffles_dir = str(out / "sniffles_output")
        args.circle_dir = str(out / "circle_output")
        args.formatter_dir = str(out / "is_formatter_output")
    if explicit_formatter_dir is not None:
        args.formatter_dir = explicit_formatter_dir

    # Set default for sniffles_dir if not provided
    if args.sniffles_dir is None:
        args.sniffles_dir = DEFAULT_SNIFFLES_OUTPUT_DIR

    # Set default for formatter_dir if not provided
    if args.formatter_dir is None:
        args.formatter_dir = DEFAULT_FORMATTER_OUTPUT_DIR

    return args


# ------------------------------------------------------------------
# Discovery helpers
# ------------------------------------------------------------------

def failed_downloads(fastq_dir: Path) -> set[str]:
    """Runs whose download_status.tsv entry is not ok; their reads are never used."""
    status_path = fastq_dir / "download_status.tsv"
    if not status_path.exists():
        return set()
    status = pd.read_csv(status_path, sep="\t", dtype=str)
    return set(status.loc[status["download_status"] != "ok", "srr_accession"])


# Downsampled runs (download_status.tsv downsample_* columns, v1.0.15): what provenance_download.json and every
# record of such a run say about it
DOWNSAMPLE_BASIS = "fraction = target bases / bases of the downloaded file (sra-stat for an .sra, counted for an ENA FASTQ)"
DOWNSAMPLE_SAMPLING = "each read kept with probability fraction: random.Random(seed).random() < fraction, one draw per read in file order"
DOWNSAMPLE_NOTE = "every read count and support count of this run's records is from the subsample"


def flag_downsampled(fastq_dir: Path, formatter_dir: Path) -> None:
    """Every record of a downsampled run (download_status.tsv) gets a ``downsampled`` field: the fraction kept, the
    seed, reads and bases before and after, and that its counts are from the subsample. Records of other runs are
    left as they are."""
    status_path = fastq_dir / "download_status.tsv"
    if not status_path.exists():
        return
    status = pd.read_csv(status_path, sep="\t", dtype=str).fillna("")
    if "downsample_fraction" not in status:
        return
    for _, row in status[status["downsample_fraction"] != ""].iterrows():
        sid = row["srr_accession"]
        path = formatter_dir / sid / f"{sid}_is_records.json"
        if not path.exists():
            continue
        flag = {"fraction": float(row["downsample_fraction"]), "seed": int(row["downsample_seed"]),
                **{k: int(row[f"downsample_{k}"]) for k in ("reads_before", "bases_before", "reads_after", "bases_after")},
                "basis": DOWNSAMPLE_BASIS, "sampling": DOWNSAMPLE_SAMPLING, "note": DOWNSAMPLE_NOTE}
        records = json.loads(path.read_text())
        for record in records:
            record["downsampled"] = flag
        pending = path.with_name(f".{path.name}.pending")
        pending.write_text(json.dumps(records, indent=2))
        pending.replace(path)
        logger.info(f"{sid}: {len(records)} records flagged as downsampled (fraction {flag['fraction']:.6f})")


def discover_resolve_status(ref_dir: Path) -> dict[str, dict]:
    """Read organism-keyed ref_map from resolve_status.tsv saved by the resolve stage."""
    ref_map: dict[str, dict] = {}
    status_file = ref_dir / "resolve_status.tsv"
    if not status_file.exists():
        return ref_map

    status = pd.read_csv(status_file, sep="\t")
    for _, row in status.iterrows():
        fasta = Path(row["fasta"])
        if fasta.exists():
            fai = fasta.with_suffix(".fna.fai")
            ref_map[row["organism"]] = {
                "accession": row["accession"],
                "fasta": fasta,
                "fai": fai if fai.exists() else None,
            }

    logger.info(f"Discovered {len(ref_map)} organism-keyed references from {status_file}")
    return ref_map


def discover_existing_refs(ref_dir: Path) -> dict[str, dict]:
    """Build ref_map from already-downloaded genomes on disk (accession-keyed)."""
    ref_map: dict[str, dict] = {}
    if not ref_dir.exists():
        return ref_map

    for acc_dir in sorted(ref_dir.iterdir()):
        if not acc_dir.is_dir():
            continue
        fasta_files = list(acc_dir.glob("*_genomic.fna"))
        if fasta_files:
            fasta = fasta_files[0]
            fai = fasta.with_suffix(".fna.fai")
            ref_map[acc_dir.name] = {
                "accession": acc_dir.name,
                "fasta": fasta,
                "fai": fai if fai.exists() else None,
            }
    logger.info(f"Discovered {len(ref_map)} existing references in {ref_dir}")
    return ref_map


def discover_organism_refs(
    align_dir: Path, metadata, ref_dir: Path,
    organism_col: str = "organism", accession_col: str = "srr_accession",
) -> dict[str, dict]:
    """Build organism-keyed ref_map from alignment_status.tsv on disk.

    Used by stages 1-4 which still work organism-keyed internally.
    """
    ref_map: dict[str, dict] = {}
    status_file = align_dir / "alignment_status.tsv"
    if not status_file.exists():
        return discover_existing_refs(ref_dir)

    status = pd.read_csv(status_file, sep="\t")
    sample_ref = {}
    for _, row in status.iterrows():
        ref_path = row.get("reference", "")
        if ref_path and row.get("status") == "ok":
            sample_ref[row["sample_id"]] = Path(ref_path)

    for _, row in metadata.iterrows():
        org = row.get(organism_col, "")
        sid = row.get(accession_col, "")
        if org in ref_map or not org:
            continue
        ref_path = sample_ref.get(sid)
        if ref_path and ref_path.exists():
            fai = ref_path.with_suffix(".fna.fai")
            ref_map[org] = {
                "accession": ref_path.parent.name,
                "fasta": ref_path,
                "fai": fai if fai.exists() else None,
            }

    logger.info(f"Discovered {len(ref_map)} organism-keyed references via alignment status")
    return ref_map


def build_sample_ref_map(align_dir: Path) -> dict[str, Path]:
    """Read alignment_status.tsv and return {sample_id: ref_fasta_path}.

    Used by stages 5+ which work sample-keyed.
    """
    sample_refs: dict[str, Path] = {}
    status_file = align_dir / "alignment_status.tsv"
    if not status_file.exists():
        logger.warning(f"alignment_status.tsv not found in {align_dir}")
        return sample_refs

    status = pd.read_csv(status_file, sep="\t")
    for _, row in status.iterrows():
        ref_path = row.get("reference", "")
        if ref_path and row.get("status") == "ok":
            p = Path(ref_path)
            if p.exists():
                sample_refs[row["sample_id"]] = p

    logger.info(f"Built sample ref map: {len(sample_refs)} samples with references")
    return sample_refs


def discover_sample_tables(
    step_dir: Path, metadata: pd.DataFrame, accession_col: str = "srr_accession",
) -> dict[str, Path | None]:
    """Scan for per-sample .table.txt files: {step_dir}/{sample_id}/{sample_id}.table.txt"""
    results: dict[str, Path | None] = {}
    if not step_dir.exists():
        return results

    for _, row in metadata.iterrows():
        sid = row[accession_col]
        table = step_dir / sid / f"{sid}.table.txt"
        results[sid] = table if table.exists() else None

    found = sum(1 for v in results.values() if v)
    logger.info(f"Discovered {found}/{len(results)} existing tables in {step_dir}")
    return results


def discover_sample_circle_dirs(
    circle_dir: Path, metadata: pd.DataFrame, accession_col: str = "srr_accession",
) -> dict[str, Path | None]:
    """Scan for per-sample circle output: {circle_dir}/{sample_id}/{sample_id}_circle_summary.tsv"""
    results: dict[str, Path | None] = {}
    if not circle_dir.exists():
        return results

    for _, row in metadata.iterrows():
        sid = row[accession_col]
        sample_circle_dir = circle_dir / sid
        summary = sample_circle_dir / f"{sid}_circle_summary.tsv"
        results[sid] = sample_circle_dir if summary.exists() else None

    found = sum(1 for v in results.values() if v)
    logger.info(f"Discovered {found}/{len(results)} circle output directories in {circle_dir}")
    return results


def check_stage(stage: str, results: dict, wanted: list[str], out_dir: Path) -> None:
    """List the samples a stage gave no result for; stop when it gave none at all.

    The list is written to failed_samples.tsv in the stage's output directory
    and replaced on every run. Samples that did get through carry on, so one
    bad sample does not hold back the rest of its batch.
    """
    failed = [sid for sid in wanted if not results.get(sid)]
    status_path = out_dir / "failed_samples.tsv"
    if failed:
        out_dir.mkdir(parents=True, exist_ok=True)
        status_path.write_text("sample_id\tstage\n" + "".join(f"{sid}\t{stage}\n" for sid in failed))
        logger.error(f"{stage}: no result for {len(failed)}/{len(wanted)} samples, listed in {status_path}")
    else:
        status_path.unlink(missing_ok=True)
    if wanted and len(failed) == len(wanted):
        logger.error(f"{stage}: no sample got through")
        sys.exit(1)


def main():
    args = parse_args()

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )

    metadata = pd.read_csv(args.metadata, sep="\t")
    logger.info(f"Loaded {len(metadata)} samples from {args.metadata}")
    # Metagenome runs are not isolates: their labels resolve to host genomes (human, pig) or to
    # metagenome assemblies, not to the genome the reads came from
    metagenome = metadata.get("organism", pd.Series("", index=metadata.index)).fillna("").str.contains("metagenome", case=False)
    if metagenome.any():
        Path(args.fastq_dir).mkdir(parents=True, exist_ok=True)
        excluded = metadata.loc[metagenome, ["srr_accession", "organism"]].assign(reason="metagenome")
        excluded.rename(columns={"srr_accession": "sample_id"}).to_csv(
            Path(args.fastq_dir) / "excluded_samples.tsv", sep="\t", index=False)
        metadata = metadata[~metagenome]
        logger.info(f"Excluded {int(metagenome.sum())} metagenome runs; {len(metadata)} samples left")

    fastq_dir = Path(args.fastq_dir)
    steps = set(args.steps)
    step_dirs = {"download": args.fastq_dir, "resolve": args.ref_dir, "index": args.ref_dir,
                 "align": args.align_dir, "is_ref": args.is_dir, "tldr": args.tldr_dir,
                 "sniffles": args.sniffles_dir, "circle": args.circle_dir, "format": args.formatter_dir}
    extra = {}
    if "sniffles" in steps:
        extra["sniffles_command"] = " ".join(SnifflesRunner.command("<bam>", "<vcf>", "<reference>", 500, 3, False))
    write_provenance(sorted({step_dirs[s] for s in steps}), "run_pipeline", vars(args), extra)
    tldr_results: dict[str, Path | None] = {}
    circle_results: dict[str, Path | None] = {}

    # ── Stage 1: Download FASTQs ─────────────────────────────────────
    if "download" in steps:
        logger.info("=" * 60)
        logger.info("STAGE 1: download — fetching FASTQs via kingfisher")
        logger.info("=" * 60)

        downloader = SRADownloader(output_dir=args.fastq_dir)
        result_df = downloader.download_batch(
            metadata, limit=args.download_limit,
        )

        status_path = Path(args.fastq_dir) / "download_status.tsv"
        result_df.to_csv(status_path, sep="\t", index=False)
        logger.info(f"Download status saved to {status_path}")
        # per run: how it was downloaded (the method order it was given, the methods tried in order, the one
        # that worked) and which tool wrote its FASTQ
        write_provenance([args.fastq_dir], "download", vars(args), {"runs": {
            row["srr_accession"]: {"download_status": row.get("download_status", ""), "download_method": row.get("download_method", ""),
                                   "download_methods": ",".join(downloader.method_order.get(row["srr_accession"], [])),
                                   "download_attempts": downloader.attempts.get(row["srr_accession"], []),
                                   "fastq_written": row.get("fastq_written", ""), "fastq_tool": FASTQ_TOOLS.get(row.get("fastq_written", ""), ""),
                                   **({"downsample": {**downloader.downsampled[row["srr_accession"]], "basis": DOWNSAMPLE_BASIS,
                                                      "sampling": DOWNSAMPLE_SAMPLING, "note": DOWNSAMPLE_NOTE}}
                                      if row["srr_accession"] in downloader.downsampled else {})}
            for _, row in result_df.iterrows()}})

        ok = (result_df["download_status"] == "ok").sum()
        logger.info(f"Downloaded {ok}/{len(result_df)} samples")

    # ── Stage 2: Resolve reference genomes ───────────────────────────
    ref_map: dict[str, dict] = {}
    if "resolve" in steps:
        logger.info("=" * 60)
        logger.info("STAGE 2: resolve — downloading reference genomes")
        logger.info("=" * 60)

        resolver = ReferenceGenomeResolver(
            output_dir=args.ref_dir,
            override_tsv=Path(args.override_tsv) if args.override_tsv else None,
        )
        ref_map = resolver.resolve_all(metadata)
        pd.DataFrame([{"organism": o, "accession": a, "length": n} for o, (a, n) in resolver.refused.items()],
                     columns=["organism", "accession", "length"]).to_csv(
            Path(args.ref_dir) / "reference_refused.tsv", sep="\t", index=False)
        # organisms whose lookup kept getting an error from NCBI: their samples fail at the reference step
        pd.DataFrame([{"organism": o, "reason": r} for o, r in resolver.lookup_failed.items()],
                     columns=["organism", "reason"]).to_csv(
            Path(args.ref_dir) / "lookup_failed.tsv", sep="\t", index=False)

        # Save organism -> reference mapping for use by later steps in separate jobs
        status_path = Path(args.ref_dir) / "resolve_status.tsv"
        rows = []
        for org, info in ref_map.items():
            if info:
                rows.append({
                    "organism": org,
                    "accession": info["accession"],
                    "fasta": str(info["fasta"]),
                    "resolved_by": resolver.resolved_by.get(org, ""),
                })
        if rows:
            pd.DataFrame(rows).to_csv(status_path, sep="\t", index=False)
            logger.info(f"Resolve status saved to {status_path}")

    # ── Stage 3: Build minimap2 indices ──────────────────────────────
    if "index" in steps:
        logger.info("=" * 60)
        logger.info("STAGE 3: index — building minimap2 indices")
        logger.info("=" * 60)

        aligner = Aligner(
            output_dir=args.align_dir,
            preset=args.preset,
            threads=args.threads,
            sort_memory=args.sort_memory,
        )

        if not ref_map:
            ref_map = discover_resolve_status(Path(args.ref_dir))
        if not ref_map:
            ref_map = discover_existing_refs(Path(args.ref_dir))

        # One index per reference and preset; PacBio presets need the reads, so runs not yet
        # downloaded get their index in the align step. A failed download's reads are never read.
        fastq_dir = Path(args.fastq_dir)
        failed = failed_downloads(fastq_dir)
        for _, row in metadata.iterrows():
            if row["srr_accession"] in failed:
                continue
            info = ref_map.get(row.get("organism", ""))
            try:
                fq = find_fastq(fastq_dir, row["srr_accession"]) if info and fastq_dir.is_dir() else None
            except ValueError:
                fq = None  # reported by the align step
            if fq:
                aligner.index(info["fasta"], args.preset or pick_preset(fq, row.get("platform", "")))

    # ── Stage 4: Align reads ─────────────────────────────────────────
    if "align" in steps:
        logger.info("=" * 60)
        logger.info("STAGE 4: align — minimap2 + samtools sort")
        logger.info("=" * 60)

        aligner = Aligner(
            output_dir=args.align_dir,
            preset=args.preset,
            threads=args.threads,
            sort_memory=args.sort_memory,
        )

        if not ref_map:
            ref_map = discover_resolve_status(Path(args.ref_dir))
        if not ref_map:
            ref_map = discover_existing_refs(Path(args.ref_dir))

        # A run whose download failed (for example a truncated file) is not aligned even when a file exists
        failed = failed_downloads(Path(args.fastq_dir))

        sample_map = []
        skipped = 0
        refused_path = Path(args.ref_dir) / "reference_refused.tsv"
        refused = set(pd.read_csv(refused_path, sep="\t").organism) if refused_path.exists() else set()
        excluded = []
        for _, row in metadata.iterrows():
            sid = row["srr_accession"]
            org = row.get("organism", "")
            if sid in failed:
                logger.warning(f"Download of {sid} failed, not aligning it")
                skipped += 1
                continue

            ref_info = ref_map.get(org)
            if not ref_info and org in refused:
                logger.warning(f"{sid}: the reference of {org} was refused (> 20 Mb); excluded")
                excluded.append({"sample_id": sid, "organism": org, "reason": "reference_too_large"})
                continue
            if not ref_info:
                logger.warning(f"No reference for {sid} ({org}), skipping")
                skipped += 1
                continue

            try:
                fq = find_fastq(fastq_dir, sid)
            except ValueError as exc:
                logger.warning(f"{exc}, skipping")
                skipped += 1
                continue
            if not fq:
                logger.warning(f"No FASTQ found for {sid}, skipping")
                skipped += 1
                continue

            sample_map.append({
                "sample_id": sid,
                "fastq": fq,
                "reference_fasta": ref_info["fasta"],
                "platform": row.get("platform", ""),
            })

        if excluded:
            pd.DataFrame(excluded).to_csv(Path(args.align_dir) / "excluded_samples.tsv", sep="\t", index=False)
        if skipped:
            logger.info(f"Skipped {skipped} samples (no ref or FASTQ)")

        failed = skipped
        if sample_map:
            results = aligner.align_batch(sample_map)
            failed += sum(1 for r in results if not r["bam"])

            status_path = Path(args.align_dir) / "alignment_status.tsv"
            rows = []
            for r in results:
                rows.append({
                    "sample_id": r["sample_id"],
                    "fastq": str(r["fastq"]),
                    "reference": str(r["reference_fasta"]),
                    "bam": str(r["bam"]) if r["bam"] else "",
                    "status": "ok" if r["bam"] else "failed",
                    "mapping_rate": r.get("mapping_rate", ""),
                })
            # Samples aligned before (another run on part of the table) keep their rows
            table = pd.DataFrame(rows)
            if status_path.exists():
                earlier = pd.read_csv(status_path, sep="\t", dtype=str, keep_default_na=False)
                table = pd.concat([earlier[~earlier.sample_id.isin(table.sample_id)], table])
            table.to_csv(status_path, sep="\t", index=False)
            logger.info(f"Alignment status saved to {status_path}")

        if failed:
            logger.error(f"Alignment incomplete: {failed} samples failed or lack inputs")
        if failed == len(metadata):
            sys.exit(1)

    # ── Stage 5: IS reference ────────────────────────────────────────
    if "is_ref" in steps:
        logger.info("=" * 60)
        logger.info("STAGE 5: is_ref — building IS element reference")
        logger.info("=" * 60)

        builder = ISReferenceBuilder(output_dir=args.is_dir)
        builder.build(families=args.is_families)

    # ── Build sample-level ref_map for stages 6+ ─────────────────────
    sample_refs: dict[str, Path] = {}
    needs_sample_refs = steps & {"tldr", "sniffles", "circle", "format"}
    if needs_sample_refs:
        sample_refs = build_sample_ref_map(Path(args.align_dir))
        if not sample_refs:
            # Fall back: build from organism ref_map + metadata
            if not ref_map:
                ref_map = discover_organism_refs(
                    Path(args.align_dir), metadata, Path(args.ref_dir),
                )
            for _, row in metadata.iterrows():
                sid = row["srr_accession"]
                org = row.get("organism", "")
                ref_info = ref_map.get(org)
                if ref_info:
                    sample_refs[sid] = Path(ref_info["fasta"])
            if sample_refs:
                logger.info(f"Built sample ref map from organism refs: {len(sample_refs)} samples")

    # ── Stage 6: tldr ────────────────────────────────────────────────
    if "tldr" in steps:
        logger.info("=" * 60)
        logger.info("STAGE 6: tldr — detecting transposon insertions")
        logger.info("=" * 60)

        is_ref_path = Path(args.is_dir) / "is_reference.fa"
        if not is_ref_path.exists():
            logger.error(f"IS reference not found: {is_ref_path}")
            logger.error("Run the is_ref step first.")
            sys.exit(1)

        runner = TldrRunner(
            output_dir=args.tldr_dir,
            alignment_dir=args.align_dir,
        )
        tldr_results = runner.run_batch(
            metadata=metadata,
            ref_map=sample_refs,
            is_ref=is_ref_path,
            procs=args.tldr_procs,
            parallel=args.parallel,
        )

        ok = sum(1 for v in tldr_results.values() if v)
        logger.info(f"tldr: {ok}/{len(tldr_results)} samples produced results")

    # ── Stage 6alt: Sniffles2 ────────────────────────────────────────
    sniffles_results: dict[str, Path | None] = {}
    if "sniffles" in steps:
        logger.info("=" * 60)
        logger.info("STAGE 6alt: sniffles — detecting insertions with Sniffles2")
        logger.info("=" * 60)

        runner = SnifflesRunner(
            output_dir=args.sniffles_dir,
            alignment_dir=args.align_dir,
        )
        sniffles_results = runner.run_batch(
            metadata=metadata,
            ref_map=sample_refs,
            parallel=args.parallel,
        )

        ok = sum(1 for v in sniffles_results.values() if v)
        logger.info(f"Sniffles2: {ok}/{len(sniffles_results)} samples produced results")
        check_stage("sniffles", sniffles_results, list(metadata["srr_accession"]), Path(args.sniffles_dir))

    # ── Stage 7: Circle detection ─────────────────────────────────────
    if "circle" in steps:
        logger.info("=" * 60)
        logger.info("STAGE 7: circle — detecting IS circular intermediates")
        logger.info("=" * 60)

        # Discover insertion tables if neither tldr nor sniffles ran in this session
        insertion_results = {}
        if any(tldr_results.values()):
            insertion_results = tldr_results
            logger.info("Using tldr results for circle detection")
        elif any(sniffles_results.values()):
            insertion_results = sniffles_results
            logger.info("Using Sniffles2 results for circle detection")
        elif not steps & {"tldr", "sniffles"}:
            # Neither caller ran in this session: use the tables on disk
            insertion_results = discover_sample_tables(
                Path(args.tldr_dir), metadata,
            )
            if not any(insertion_results.values()):
                insertion_results = discover_sample_tables(
                    Path(args.sniffles_dir), metadata,
                )
                if any(insertion_results.values()):
                    logger.info("Using discovered Sniffles2 results for circle detection")
            else:
                logger.info("Using discovered tldr results for circle detection")

        if not any(insertion_results.values()):
            logger.error("No insertion tables found. Run tldr or sniffles step first.")
            sys.exit(1)

        finder = CircleFinder(
            output_dir=args.circle_dir,
            min_overlap=args.min_overlap,
            threads=args.threads,
            sort_memory=args.sort_memory,
        )
        circle_results = finder.run_batch(
            tldr_results=insertion_results,
            metadata=metadata,
            fastq_dir=args.fastq_dir,
            ref_map=sample_refs if sample_refs else None,
            parallel=args.parallel,
        )

        ok = sum(1 for v in circle_results.values() if v)
        logger.info(
            f"Circle detection: {ok}/{len(circle_results)} samples processed"
        )
        check_stage("circle", circle_results, [s for s, t in insertion_results.items() if t], Path(args.circle_dir))

    # ── Stage 8: IS formatting ────────────────────────────────────────
    if "format" in steps:
        logger.info("=" * 60)
        logger.info("STAGE 8: format — extracting IS elements + flanking regions")
        logger.info("=" * 60)

        # Use the circle output on disk only when the circle stage did not run in this session
        if "circle" not in steps:
            circle_results = discover_sample_circle_dirs(
                Path(args.circle_dir), metadata,
            )

        if not any(circle_results.values()):
            logger.error(
                "No circle detection output found. Run circle step first."
            )
            sys.exit(1)

        formatter = ISFormatter(
            output_dir=args.formatter_dir,
            flank_size=args.formatter_flank_size,
            require_th_reads=args.require_th,
            threads=args.threads,
        )
        # Polishing aligns reads with the preset of the sample's genome alignment, read from the
        # minimap2 command line in the BAM header.
        presets = {}
        for sample_id, circle_dir in circle_results.items():
            bam = Path(args.align_dir) / f"{sample_id}.sorted.bam"
            if not circle_dir:
                continue
            if not bam.exists():
                logger.warning(f"{sample_id}: no genome BAM in {args.align_dir}; polishing uses {DEFAULT_MINIMAP2_PRESET}")
                continue
            with pysam.AlignmentFile(str(bam)) as handle:
                commands = [pg.get("CL", "") for pg in handle.header.to_dict().get("PG", []) if pg.get("PN") == "minimap2"]
            presets[sample_id] = next((m.group(1) for cl in commands for m in [re.search(r"-x (\S+)", cl)] if m), "")
        format_results = formatter.run_batch(
            circle_results=circle_results,
            parallel=args.parallel,
            platforms=dict(zip(metadata["srr_accession"], metadata.get("platform", pd.Series(dtype=str)).fillna(""))),
            references=sample_refs,
            presets=presets,
        )

        flag_downsampled(fastq_dir, Path(args.formatter_dir))
        ok = sum(1 for v in format_results.values() if v)
        logger.info(
            f"IS formatting: {ok}/{len(format_results)} samples processed"
        )
        check_stage("format", format_results, [s for s, d in circle_results.items() if d], Path(args.formatter_dir))

    logger.info("Pipeline complete.")


if __name__ == "__main__":
    main()
