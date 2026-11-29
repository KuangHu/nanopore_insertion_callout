"""Evidence slice: the reads of one sample that the calls and records depend on.

Production reads and BAMs are deleted after a batch, so each sample keeps one CRAM from
which every step after Sniffles can be rerun (``samtools fastq`` gives back the reads):

  reads kept, always:  junction reads: tail-head (clipped included) and multi-pass reads of
                       the circle step, and partial-circle reads
  reads kept, capped:  boundary reads of each call (genome-head and tail-genome reads of the
                       circle step, its support reads, Sniffles RNAMES), reads aligned within
                       FLANK bp of an INS, DUP or BND call (both breakend ends), and other
                       reads mapped to an element (circle baits, partial-circle references;
                       they can sit on resident copies far from any call): at most ``cap`` per
                       call, per window and per element, picked by a hash of the read name
                       (all of them when ``cap`` is None)

  <sample>.evidence.cram       genome alignments of the kept reads (primary, supplementary),
                               plus unmapped records for kept reads with no genome alignment
                               (reads unmapped in the genome, extra CLR subreads), with the
                               used reference embedded; nanopore qualities optionally in
                               QUAL_BINS
  <sample>.sniffles.vcf.gz     the full Sniffles VCF (all SV types)
  <sample>.evidence.json       counts, read statistics, minimap2 preset, CRAM checksum
  provenance_evidence_slice.json

The reads come back with ``restore_fastq`` (scripts/slice_to_fastq.py), not ``samtools fastq``:
samtools 1.17 drops records that share a name with the one before, which CLR subreads of one ZMW
do. The CRAM is checked before the slice counts as written: ``restore_fastq`` must give back
exactly the kept FASTQ records (names, bases and qualities, as a multiset), and its md5 is
recorded. Any failure raises, so the caller marks the sample failed.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import pysam

from .provenance import write_provenance
from .utils import sort_temp

FLANK = 5000
MATE = re.compile(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]")
# Nanopore quality bins: (upper bound of the bin, value written), Phred
QUAL_BINS = [(5, 3), (10, 8), (15, 13), (20, 18), (25, 23), (30, 28), (40, 35), (93, 45)]
BIN_TABLE = str.maketrans({chr(33 + q): chr(33 + next(v for hi, v in QUAL_BINS if q <= hi)) for q in range(94)})
PROFILE_READS = 20000  # reads the quality profile is taken from
csv.field_size_limit(2 ** 31 - 1)


def call_windows(vcf: Path, table: Path | None, flank: int = FLANK) -> dict[str, list[tuple[int, int]]]:
    """Merged 0-based windows, per contig, of FLANK bp around every INS, DUP and BND call."""
    points: list[tuple[str, int]] = []
    with open(vcf) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            svtype = re.search(r"SVTYPE=([A-Z]+)", f[7])
            if not svtype or svtype.group(1) not in ("INS", "DUP", "BND"):
                continue
            points.append((f[0], int(f[1])))
            end = re.search(r"(?:^|;)END=(\d+)", f[7])
            if end:
                points.append((f[0], int(end.group(1))))
            mate = MATE.search(f[4])
            if mate:
                points.append((mate.group(1), int(mate.group(2))))
    if table and Path(table).exists():
        with open(table) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                points.append((row["Chrom"], int(row["Start"])))
    windows: dict[str, list[tuple[int, int]]] = {}
    for contig, pos in sorted(points):
        start, end = max(0, pos - flank), pos + flank
        spans = windows.setdefault(contig, [])
        if spans and start <= spans[-1][1]:
            spans[-1] = (spans[-1][0], max(spans[-1][1], end))
        else:
            spans.append((start, end))
    return windows


def _rank(name: str) -> str:
    return hashlib.md5(name.encode()).hexdigest()


def _capped(groups: dict, cap: int | None, always: set[str]) -> set[str]:
    """Names to keep from each group: all of them, or the ``cap`` with the lowest name hash
    among those not kept anyway."""
    kept = set()
    for names in groups.values():
        rest = sorted(set(names) - always, key=_rank)
        kept.update(rest if cap is None else rest[:cap])
    return kept


JUNCTION_TYPES = {"tail_head", "tail_head_clipped", "multipass_circle"}


def junction_reads(sample_id: str, table: Path | None, circle_dir: Path | None,
                   partial_dir: Path | None) -> tuple[set[str], dict[str, list[str]]]:
    """The reads the circle, partial-circle and calling steps name as evidence: junction reads
    (kept always), and boundary reads per call (kept up to the cap)."""
    always: set[str] = set()
    boundary: dict[str, list[str]] = defaultdict(list)
    if table and Path(table).exists():
        with open(table) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                boundary[row.get("UUID", "")].extend(n for n in (row.get("Rnames") or "").split(",") if n)
    if circle_dir:
        reads = Path(circle_dir) / f"{sample_id}_circle_reads.tsv"
        summary = Path(circle_dir) / f"{sample_id}_circle_summary.tsv"
        if reads.exists():
            with open(reads) as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    if row["junction_type"] in JUNCTION_TYPES:
                        always.add(row["read_id"])
                    else:
                        boundary[row["is_uuid"]].append(row["read_id"])
        if summary.exists():
            with open(summary) as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    for key in ("tail_head_read_ids", "multipass_read_ids"):
                        always.update(n for n in (row.get(key) or "").split(",") if n)
                    boundary[row["is_uuid"]].extend(n for n in (row.get("support_read_ids") or "").split(",") if n)
    if partial_dir:
        reads = Path(partial_dir) / f"{sample_id}_partial_circle_reads.tsv"
        if reads.exists():
            with open(reads) as handle:
                always.update(row["read_name"] for row in csv.DictReader(handle, delimiter="\t"))
    return always, boundary


COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def restore_fastq(cram: Path, reference: Path | None = None):
    """The slice's reads as (name, bases, qualities), in the CRAM's order: every primary and
    unmapped record, turned back to the read's own strand."""
    with pysam.AlignmentFile(str(cram), reference_filename=str(reference) if reference else None) as handle:
        for read in handle.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary:
                continue
            seq = read.query_sequence or ""
            qual = pysam.array_to_qualitystring(read.query_qualities) if read.query_qualities is not None else ""
            if read.is_reverse:
                seq, qual = seq.translate(COMPLEMENT)[::-1], qual[::-1]
            yield read.query_name, seq, qual


def _digest(records) -> str:
    """Order-free checksum of (name, bases, qualities) records."""
    total = Counter(hashlib.md5(f"{n}\t{s}\t{q}".encode()).hexdigest() for n, s, q in records)
    return hashlib.md5("".join(f"{k}{v}" for k, v in sorted(total.items())).encode()).hexdigest()


def _n50(lengths: list[int]) -> int:
    half, acc = sum(lengths) / 2, 0
    for length in sorted(lengths, reverse=True):
        acc += length
        if acc >= half:
            return length
    return 0


def make_slice(sample_id: str, fastq: Path, genome_bam: Path, reference: Path, vcf: Path, table: Path | None,
               circle_dir: Path | None, partial_dir: Path | None, out_dir: Path, cap: int | None = None,
               bin_qualities: bool = False) -> dict:
    """Write and check the evidence slice of one sample in ``out_dir``; returns its summary."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    windows = call_windows(vcf, table)
    always, by_call = junction_reads(sample_id, table, circle_dir, partial_dir)

    # Reads per call window, and the preset the genome alignment used
    by_window = defaultdict(list)
    with pysam.AlignmentFile(str(genome_bam)) as bam:
        header = bam.header.to_dict()
        lengths = dict(zip(bam.references, bam.lengths))
        for contig, spans in windows.items():
            for start, end in spans:
                if contig in lengths:
                    for read in bam.fetch(contig, start, min(end, lengths[contig])):
                        by_window[(contig, start)].append(read.query_name)
    commands = [pg.get("CL", "") for pg in header.get("PG", []) if pg.get("PN") == "minimap2"]
    preset = next((m.group(1) for cl in commands for m in [re.search(r"-x (\S+)", cl)] if m), "")

    # Other reads per element, from the circle and partial-circle alignments
    by_element = defaultdict(list)
    for path in ([Path(circle_dir) / f"{sample_id}.circle.sorted.bam"] if circle_dir else []) + \
                ([Path(partial_dir) / f"{sample_id}.partial.nsorted.bam"] if partial_dir else []):
        if path.exists():
            with pysam.AlignmentFile(str(path), check_sq=False) as bam:
                for read in bam.fetch(until_eof=True):
                    if not read.is_unmapped:
                        by_element[read.reference_name].append(read.query_name)
    boundary_kept = _capped(by_call, cap, always)
    window_kept = _capped(by_window, cap, always)
    element_kept = _capped(by_element, cap, always)
    keep = always | boundary_kept | window_kept | element_kept

    # FASTQ pass: the kept records, and read statistics of the whole run
    binned = bin_qualities and "map-ont" in preset
    kept_records, read_lengths, mean_q = [], [], Counter()
    opener = gzip.open if str(fastq).endswith(".gz") else open
    with opener(fastq, "rt") as source:
        while True:
            head = source.readline()
            if not head:
                break
            seq, _, qual = source.readline().rstrip("\n"), source.readline(), source.readline().rstrip("\n")
            read_lengths.append(len(seq))
            if qual and len(read_lengths) <= PROFILE_READS:
                error = sum(10 ** (-(ord(c) - 33) / 10) for c in qual) / len(qual)
                mean_q[min(60, int(-10 * math.log10(max(error, 1e-6))))] += 1
            name = head[1:].split(None, 1)[0]
            if name in keep:
                kept_records.append((name, seq, qual.translate(BIN_TABLE) if binned else qual))

    # Genome records of the kept reads; kept FASTQ records without a primary genome record
    # (unmapped there, or another subread of the same ZMW) become unmapped records
    pending_bam = Path(os.environ.get("CYCLE_TMP") or out_dir) / f".{sample_id}.slice.unsorted.bam"
    primary: dict[str, list[int]] = defaultdict(list)
    with pysam.AlignmentFile(str(genome_bam)) as bam, pysam.AlignmentFile(str(pending_bam), "wb", template=bam) as sink:
        for read in bam.fetch(until_eof=True):
            if read.query_name not in keep or read.is_secondary:
                continue
            if binned and read.query_qualities is not None:
                read.query_qualities = pysam.qualitystring_to_array(
                    pysam.array_to_qualitystring(read.query_qualities).translate(BIN_TABLE))
            if not read.is_supplementary:
                primary[read.query_name].append(read.query_length)
            sink.write(read)
        for name, seq, qual in kept_records:
            if len(seq) in primary.get(name, []):
                primary[name].remove(len(seq))
                continue
            record = pysam.AlignedSegment(sink.header)
            record.query_name, record.query_sequence, record.flag = name, seq, 4
            record.query_qualities = pysam.qualitystring_to_array(qual) if qual else None
            sink.write(record)
    cram = out_dir / f"{sample_id}.evidence.cram"
    tmp_cram = out_dir / f".{sample_id}.evidence.cram.pending"
    subprocess.run(f"samtools sort -@ 2 {' '.join(sort_temp(sample_id + '.slice'))} -o - {pending_bam} | samtools view -C -T {reference} "
                   f"--output-fmt-option embed_ref=1 -o {tmp_cram} -", shell=True, check=True)
    pending_bam.unlink()

    # Check: the CRAM gives back exactly the kept records
    restored = list(restore_fastq(tmp_cram))
    if len(restored) != len(kept_records) or _digest(restored) != _digest(kept_records):
        raise RuntimeError(f"{sample_id}: CRAM gives back {len(restored)} reads, expected {len(kept_records)} "
                           "or different bases or qualities")
    tmp_cram.replace(cram)
    subprocess.run(["samtools", "index", str(cram)], check=True)
    md5 = hashlib.md5(cram.read_bytes()).hexdigest()

    vcf_out = out_dir / f"{sample_id}.sniffles.vcf.gz"
    with open(vcf, "rb") as source, gzip.open(vcf_out, "wb") as sink:
        shutil.copyfileobj(source, sink)
    write_provenance([out_dir], "evidence_slice", {"sample_id": sample_id, "cap": cap, "bin_qualities": bin_qualities,
                                                   "flank": FLANK, "reference": str(reference)})
    genome_length = sum(lengths.values())
    info = {
        "sample_id": sample_id,
        "cap": cap,
        "qualities_binned": binned,
        "preset": preset,
        "n_windows": sum(len(s) for s in windows.values()),
        "n_junction_reads": len(always),
        "n_boundary_reads": len({n for names in by_call.values() for n in names} - always),
        "n_boundary_reads_kept": len(boundary_kept),
        "n_window_reads": len({n for names in by_window.values() for n in names}),
        "n_window_reads_kept": len(window_kept),
        "n_element_reads": len({n for names in by_element.values() for n in names}),
        "n_element_reads_kept": len(element_kept),
        "n_records_kept": len(kept_records),
        "n_reads": len(read_lengths),
        "bases": sum(read_lengths),
        "read_n50": _n50(read_lengths),
        "depth": round(sum(read_lengths) / genome_length, 1) if genome_length else None,
        "read_mean_q_histogram_first_reads": dict(sorted(mean_q.items())),
        "fastq_bytes": Path(fastq).stat().st_size,
        "cram_bytes": cram.stat().st_size,
        "cram_md5": md5,
        "vcf_gz_bytes": vcf_out.stat().st_size,
    }
    (out_dir / f"{sample_id}.evidence.json").write_text(json.dumps(info, indent=2))
    return info

