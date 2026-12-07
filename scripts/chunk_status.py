#!/usr/bin/env python3
"""Completion gate for one chunk: a status table per sample, and failure if any sample failed.

Usage:
    python scripts/chunk_status.py --sample-list chunk.tsv --chunk-dir CHUNK --log chunk.log [--log ...] \
        [--out CHUNK/sample_status.tsv] [--first-step STEP] [--last-step STEP]

The chunk directory holds the usual step directories (sra_downloads, alignments, sniffles_output,
circle_output, is_formatter_output, partial_circle_output, evidence_slices). Step exit codes are
not trusted: each sample's outputs are checked step by step, and the samples each step listed in
its failed_samples.tsv count as failed there. A sample is

  done      every step it needed has its output (a sample whose circle step found no element
            needs no formatter, annotation or partial-circle output)
  excluded  a metagenome run, refused at download as short reads, or its reference was refused
            as too large (sra_downloads/ and alignments/excluded_samples.tsv)
  failed    the first step without its output is named, with the reason. A sample whose organism's
            reference lookup kept getting an NCBI error (reference_genomes/lookup_failed.tsv) fails at
            the reference step with that error as the reason. A circle or partial-circle
            mapping stopped at its time limit (cycle/utils.py mapping_time_limit) leaves MAPPING_TIME
            in the sample's step folder; its text, "mapping time: ...", is the reason

``memory`` is yes when the logs show the sample's step was killed (SIGKILL, SIGPIPE from a killed
pipe partner, out of memory): such failures are retried once with more memory. A mapping-time
failure is never one: more memory would not shorten the mapping. ``flag`` is reference_mismatch
when fewer than --min-mapping-rate of the sample's primary reads aligned to its reference (panel: median 0.92; the four samples under 0.05 were a metagenome, two runs labelled
"bacterium" and a likely mislabelled run; PacBio RS runs sit at 0.08-0.45 because many ZMWs give
only short unmappable subreads). The table is written to --out; the script exits 1 when any sample
failed. --first-step and --last-step check only the steps between them (STEPS order): a release-
candidate run makes no evidence slices (--last-step partial), and a rerun from slices starts at the
circle step (--first-step circle).
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cycle.utils import MAPPING_TIME

STEPS = ["download", "reference", "align", "sniffles", "circle", "format", "orf", "evidence", "guide", "partial", "slice"]
STEP_DIRS = {"download": "sra_downloads", "reference": "reference_genomes", "align": "alignments", "sniffles": "sniffles_output",
             "circle": "circle_output", "format": "is_formatter_output", "partial": "partial_circle_output",
             "slice": "evidence_slices"}
# a circle summary's support_read_ids can pass csv's default field limit (131,072 characters)
csv.field_size_limit(2 ** 31 - 1)
MEMORY = re.compile(r"SIGKILL|SIGPIPE|Signals\.SIGKILL|out of memory|oom[-_ ]kill|MemoryError|Cannot allocate memory|"
                    r"exit status -9|exit status 137|\bKilled\b", re.IGNORECASE)


def rows(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sample_status(sid: str, chunk: Path, listed_failed: dict, steps: list[str] = STEPS,
                  lookup_error: str = "") -> tuple[str, str, str]:
    """(status, failed step, reason) of one sample: the first of ``steps``, in pipeline order, that
    listed the sample as failed or left no output for it. ``lookup_error``: the error of its organism's
    reference lookup, if that kept failing."""
    for listed in (chunk / "sra_downloads" / "excluded_samples.tsv", chunk / "alignments" / "excluded_samples.tsv"):
        reason = {r["sample_id"]: r["reason"] for r in rows(listed)}.get(sid)
        if reason:
            return "excluded", listed.parent.name, reason
    download = {r.get("srr_accession"): r.get("download_status") for r in rows(chunk / "sra_downloads" / "download_status.tsv")}
    if download.get(sid) == "short_reads":
        return "excluded", "download", "short reads"
    align = {r["sample_id"]: r for r in rows(chunk / "alignments" / "alignment_status.tsv")}
    summary = chunk / "circle_output" / sid / f"{sid}_circle_summary.tsv"
    fmt = chunk / "is_formatter_output" / sid
    records = fmt / f"{sid}_is_records.json"
    annotated = fmt / f"{sid}_is_records_annotated.json"

    def has_records():
        return records.exists() and bool(json.loads(records.read_text()))

    checks = [
        ("download", lambda: sid in download and download[sid] != "ok", f"download_status {download.get(sid)}"),
        ("reference", lambda: bool(lookup_error), f"reference lookup failed: {lookup_error}"),
        ("align", lambda: sid not in align or align[sid].get("status") != "ok"
         or not (chunk / "alignments" / f"{sid}.sorted.bam").exists(), "no BAM with status ok"),
        ("sniffles", lambda: not (chunk / "sniffles_output" / sid / f"{sid}.table.txt").exists(), "no insertion table"),
        ("circle", lambda: not summary.exists(), "no circle summary"),
        # a sample whose circle step found no element needs nothing more until its slice
        ("format", lambda: bool(rows(summary)) and not fmt.is_dir(), "no formatter output"),
        ("orf", lambda: has_records() and not annotated.exists(), "no annotated records"),
        ("evidence", lambda: has_records() and "boundary_convention" not in json.loads(annotated.read_text())[0],
         "records without element evidence"),
        ("guide", lambda: has_records() and not (fmt / f"{sid}_is_records_guide.json").exists(), "no guide records"),
        ("partial", lambda: has_records() and not (chunk / "partial_circle_output" / sid / "complete.json").exists(),
         "partial-circle step not complete"),
        ("slice", lambda: not (chunk / "evidence_slices" / sid / "SLICE_OK").exists(), "no checked evidence slice"),
    ]
    for step, missing, reason in checks:
        if step not in steps:
            continue
        listed = sid in listed_failed.get(step, set())
        if listed or missing():
            marker = chunk / STEP_DIRS.get(step, "") / sid / MAPPING_TIME
            if step in ("circle", "partial") and marker.exists():
                return "failed", step, marker.read_text().strip()
            return "failed", step, f"listed as failed by the {step} step" if listed else reason
    return "done", "", ""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample-list", required=True)
    parser.add_argument("--chunk-dir", required=True)
    parser.add_argument("--log", action="append", default=[], help="chunk log(s) searched for memory kills")
    parser.add_argument("--out")
    parser.add_argument("--min-mapping-rate", type=float, default=0.05)
    parser.add_argument("--first-step", choices=STEPS, default=STEPS[0])
    parser.add_argument("--last-step", choices=STEPS, default=STEPS[-1])
    args = parser.parse_args()
    steps = STEPS[STEPS.index(args.first_step):STEPS.index(args.last_step) + 1]
    chunk = Path(args.chunk_dir)
    sample_rows = rows(Path(args.sample_list))
    samples = [r["srr_accession"] for r in sample_rows]
    lookup_failed = {r["organism"]: r["reason"] for r in rows(chunk / "reference_genomes" / "lookup_failed.tsv")}
    lookup_error = {r["srr_accession"]: lookup_failed.get(r.get("organism", ""), "") for r in sample_rows}
    listed_failed = {step: {r.get("sample_id") for r in rows(chunk / d / "failed_samples.tsv")} for step, d in STEP_DIRS.items()}
    listed_failed["slice"] = {r.get("sample_id") for r in rows(chunk / "evidence_slices" / "slice_failed.tsv")}
    log_lines = [line for path in args.log if Path(path).exists() for line in open(path, errors="replace")]

    rate = {r["sample_id"]: r.get("mapping_rate", "") for r in rows(chunk / "alignments" / "alignment_status.tsv")}
    table = []
    for sid in samples:
        status, step, reason = sample_status(sid, chunk, listed_failed, steps, lookup_error[sid])
        memory = status == "failed" and not reason.startswith("mapping time") \
            and any(sid in line and MEMORY.search(line) for line in log_lines)
        low = rate.get(sid) not in (None, "") and float(rate[sid]) < args.min_mapping_rate
        table.append({"sample_id": sid, "status": status, "failed_step": step, "reason": reason,
                      "memory": "yes" if memory else "no", "mapping_rate": rate.get(sid, ""),
                      "flag": "reference_mismatch" if low else ""})
    out = Path(args.out) if args.out else chunk / "sample_status.tsv"
    with open(out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(table[0]) if table else ["sample_id"], delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)
    counts = {s: sum(r["status"] == s for r in table) for s in ("done", "excluded", "failed")}
    print(f"{args.chunk_dir}: {counts}; memory-type failures {sum(r['memory'] == 'yes' for r in table)}; "
          f"reference mismatch {sum(r['flag'] == 'reference_mismatch' for r in table)} -> {out}")
    if counts["failed"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
