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
  <sample>.full_depth_counts.tsv
                               per record, from the full data before any read is deleted:
                               tail-head (clipped too), multi-pass, partial-circle,
                               genome-head (genome->element) and tail-genome (element->genome)
                               read counts, site depth and empty-site reads (FULL_DEPTH_FIELDS)
  <sample>.site_reads.tsv.gz   the site read ledger, from the same full data: one row per read behind
                               each of those counts (LEDGER_CLASSES) with the read's position in the
                               FASTQ, its strand and the start and end of the alignment it was counted
                               on, plus a row per record; ``counts_from_site_reads`` gives the counts
                               back from it alone (checked; the result is in the summary). It never
                               fails a slice.
  provenance_evidence_slice.json

The reads come back with ``restore_fastq`` (scripts/slice_to_fastq.py), not ``samtools fastq``:
samtools 1.17 drops records that share a name with the one before, which CLR subreads of one ZMW
do. The CRAM is checked before the slice counts as written: ``restore_fastq`` must give back
exactly the kept FASTQ records (names, bases and qualities, as a multiset), and its md5 is
recorded. Any failure raises, so the caller marks the sample failed.

The full-depth counts are permanent: a later slice of the same sample must give the same table
(else it raises), and ``attach_counts`` copies them into the records as ``full_depth_counts``
next to ``counts_basis``: full depth for the production run, and for records rerun from slices
the slice's cap, so counts recomputed from a capped slice are marked capped. An existing
``full_depth_counts`` block is never changed.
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
EMPTY_SITE_FLANK = 100  # an empty-site read aligns through the site and this many bp each side
MIN_SV = 50  # ... with no insertion or deletion this long there
RECORD_COUNT_FIELDS = ["n_tail_head_reads", "n_tail_head_clipped_reads", "n_multipass_circle_reads",
                       "n_genome_head_reads", "n_tail_genome_reads"]
FULL_DEPTH_FIELDS = RECORD_COUNT_FIELDS + ["n_partial_circle_reads", "site_depth", "n_empty_site_reads"]
RECORD_FILES = ["_is_records.json", "_is_records_annotated.json", "_is_records_guide.json"]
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


COMPLEMENT = str.maketrans("ACGTNRYKMSWBDHVacgtnrykmswbdhv", "TGCANYRMKSWVHDBtgcanyrmkswvhdb")  # IUPAC codes too


def _own_strand(read) -> tuple[str, str, str]:
    """(name, bases, qualities) of an alignment record, turned back to the read's own strand."""
    seq = read.query_sequence or ""
    qual = pysam.array_to_qualitystring(read.query_qualities) if read.query_qualities is not None else ""
    if read.is_reverse:
        seq, qual = seq.translate(COMPLEMENT)[::-1], qual[::-1]
    return read.query_name, seq, qual


def restore_fastq(cram: Path, reference: Path | None = None):
    """The slice's reads as (name, bases, qualities), in the CRAM's order: every primary and
    unmapped record, turned back to the read's own strand."""
    with pysam.AlignmentFile(str(cram), reference_filename=str(reference) if reference else None) as handle:
        for read in handle.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary:
                continue
            yield _own_strand(read)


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


def _indel_within(read, start: int, end: int) -> bool:
    """Whether the read's alignment has an insertion or deletion of MIN_SV bp or more in [start, end]."""
    pos = read.reference_start
    for op, length in read.cigartuples or []:
        if op == 1 and length >= MIN_SV and start <= pos <= end:
            return True
        if op in (2, 3) and length >= MIN_SV and pos <= end and pos + length >= start:
            return True
        if op in (0, 2, 3, 7, 8):
            pos += length
    return False


def full_depth_counts(records: Path | None, genome_bam: Path, partial_dir: Path | None, sample_id: str) -> list[dict]:
    """Per record: its read counts as called, its partial-circle reads, and from the genome BAM the
    primary reads over the insertion site (site depth) and those aligned through it, EMPTY_SITE_FLANK
    bp each side, with no insertion or deletion of MIN_SV bp there (empty-site reads)."""
    recs = json.loads(Path(records).read_text()) if records and Path(records).exists() else []
    partial = defaultdict(set)
    reads = Path(partial_dir) / f"{sample_id}_partial_circle_reads.tsv" if partial_dir else None
    if reads and reads.exists():
        with open(reads) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                partial[row["is_id"]].add(row["read_name"])
    rows = []
    with pysam.AlignmentFile(str(genome_bam)) as bam:
        for rec in recs:
            site, ce = rec.get("insertion_site") or {}, rec.get("circle_evidence") or {}
            depth = empty = 0
            if site.get("contig") in bam.references:
                lo, hi = sorted((int(site["pos_5p"]), int(site["pos_3p"])))
                for read in bam.fetch(site["contig"], max(0, lo - 1), hi):
                    if read.is_unmapped or read.is_secondary or read.is_supplementary:
                        continue
                    depth += 1
                    a, b = lo - EMPTY_SITE_FLANK, hi + EMPTY_SITE_FLANK
                    empty += read.reference_start <= a and read.reference_end >= b and not _indel_within(read, a, b)
            rows.append({"is_id": rec["is_id"], **{f: int(ce.get(f) or 0) for f in RECORD_COUNT_FIELDS},
                         "n_partial_circle_reads": len(partial.get(rec["is_id"], ())), "site_depth": depth,
                         "n_empty_site_reads": int(empty)})
    return rows


def write_full_depth_counts(rows: list[dict], path: Path) -> None:
    """Write the table; one already there must hold the same counts (they are never replaced)."""
    text = "is_id\t" + "\t".join(FULL_DEPTH_FIELDS) + "\n" + "".join(
        r["is_id"] + "\t" + "\t".join(str(r[f]) for f in FULL_DEPTH_FIELDS) + "\n" for r in rows)
    if path.exists() and path.read_text() != text:
        raise RuntimeError(f"{path} exists with other counts; full-depth counts are never replaced")
    path.write_text(text)


# Site read ledger: one row per read behind each full-depth count. Classes and the count each
# makes up; the circle classes are summed over the copies of an element (records with n_copies
# >= 2 share one element_group), as the formatter sums them.
LEDGER_CLASSES = {"tail_head": "n_tail_head_reads", "tail_head_clipped": "n_tail_head_clipped_reads",
                  "multipass_circle": "n_multipass_circle_reads", "genome_head": "n_genome_head_reads",
                  "tail_genome": "n_tail_genome_reads", "partial_circle": "n_partial_circle_reads",
                  "site": "site_depth", "empty_site": "n_empty_site_reads"}
POOLED_CLASSES = {"tail_head", "tail_head_clipped", "multipass_circle", "genome_head", "tail_genome"}
LEDGER_COLUMNS = ["is_id", "element_group", "class", "read_position", "strand", "start", "end"]


def site_read_rows(records: Path | None, genome_bam: Path, circle_dir: Path | None, partial_dir: Path | None,
                   sample_id: str) -> list[list]:
    """Per record, the reads behind its full-depth counts as [is_id, element_group, class, read name,
    strand, start, end], plus one "record" row per record. Coordinates are those of the alignment
    the read was counted on: the circle bait (circle classes), the element reference (partial
    circles, the span of the read's alignments on the back-jump's strand), the genome (site and
    empty-site reads, primary alignment). element_group is set only for records whose circle
    counts are summed over copies."""
    recs = json.loads(Path(records).read_text()) if records and Path(records).exists() else []
    circle = defaultdict(list)  # is_uuid -> [class, read, strand, start, end]
    path = Path(circle_dir) / f"{sample_id}_circle_reads.tsv" if circle_dir else None
    if path and path.exists():
        with open(path) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row.get("is_uuid"):
                    circle[row["is_uuid"]].append([row["junction_type"], row["read_id"], row["strand"],
                                                   int(row["alignment_start"]), int(row["alignment_end"])])
    partial = defaultdict(list)  # is_id -> (read, circle_start)
    path = Path(partial_dir) / f"{sample_id}_partial_circle_reads.tsv" if partial_dir else None
    if path and path.exists():
        with open(path) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                partial[row["is_id"]].append((row["read_name"], int(row["circle_start"])))
    spans = defaultdict(list)  # (read, element) -> (strand, start, end) of its alignments there
    path = Path(partial_dir) / f"{sample_id}.partial.nsorted.bam" if partial_dir else None
    wanted = {(read, is_id) for is_id, reads in partial.items() for read, _ in reads}
    if path and path.exists() and wanted:
        with pysam.AlignmentFile(str(path), check_sq=False) as bam:
            for read in bam.fetch(until_eof=True):
                if not read.is_unmapped and not read.is_secondary and (read.query_name, read.reference_name) in wanted:
                    spans[(read.query_name, read.reference_name)].append(
                        ("-" if read.is_reverse else "+", read.reference_start, read.reference_end))
    rows = []
    with pysam.AlignmentFile(str(genome_bam)) as bam:
        for rec in recs:
            is_id = rec["is_id"]
            group = (rec.get("element_group") or "") if (rec.get("n_copies") or 1) >= 2 else ""
            rows.append([is_id, group, "record", "", "", "", ""])
            rows += [[is_id, group, *r] for r in circle.get(is_id, []) if r[0] in POOLED_CLASSES]
            first_jump = {}  # a read is counted once per record: its first back-jump
            for name, circle_start in sorted(partial.get(is_id, [])):
                first_jump.setdefault(name, circle_start)
            for name, circle_start in sorted(first_jump.items()):
                found = spans.get((name, is_id), [])
                strand = next((s for s, start, _ in found if start == circle_start), ".")
                on_strand = [(start, end) for s, start, end in found if s == strand]
                rows.append([is_id, group, "partial_circle", name, strand,
                             min((a for a, _ in on_strand), default=circle_start), max((b for _, b in on_strand), default=circle_start)])
            site = rec.get("insertion_site") or {}
            if site.get("contig") in bam.references:
                lo, hi = sorted((int(site["pos_5p"]), int(site["pos_3p"])))
                for read in bam.fetch(site["contig"], max(0, lo - 1), hi):
                    if read.is_unmapped or read.is_secondary or read.is_supplementary:
                        continue
                    row = [read.query_name, "-" if read.is_reverse else "+", read.reference_start, read.reference_end]
                    rows.append([is_id, group, "site", *row])
                    a, b = lo - EMPTY_SITE_FLANK, hi + EMPTY_SITE_FLANK
                    if read.reference_start <= a and read.reference_end >= b and not _indel_within(read, a, b):
                        rows.append([is_id, group, "empty_site", *row])
    return rows


def write_site_reads(rows: list[list], positions: dict[str, int], path: Path) -> None:
    """Write the ledger (gzip, no timestamp, so equal tables give equal files) with each read as its
    position in the FASTQ; one already there must hold the same table (it is never replaced)."""
    text = "\t".join(LEDGER_COLUMNS) + "\n" + "".join(
        "\t".join(str(x) for x in (r[0], r[1], r[2], positions.get(r[3], ""), *r[4:])) + "\n" for r in rows)
    if path.exists():
        if gzip.decompress(path.read_bytes()).decode() != text:
            raise RuntimeError(f"{path} exists with other rows; the site read ledger is never replaced")
        return
    pending = path.with_name(f".{path.name}.pending")
    with open(pending, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as sink:
        sink.write(text.encode())
    pending.replace(path)


def counts_from_site_reads(path: Path) -> dict[str, dict[str, int]]:
    """The full-depth counts (FULL_DEPTH_FIELDS) of every record, from the ledger alone."""
    rows = defaultdict(int)  # (is_id or element group, class) -> reads
    group_of = {}
    with gzip.open(path, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["class"] == "record":
                group_of[row["is_id"]] = row["element_group"]
                continue
            pooled = row["class"] in POOLED_CLASSES and row["element_group"]
            rows[(row["element_group"] if pooled else row["is_id"], row["class"])] += 1
    return {is_id: {field: rows[((group if cls in POOLED_CLASSES and group else is_id), cls)]
                    for cls, field in LEDGER_CLASSES.items()} for is_id, group in group_of.items()}


def attach_counts(records_dir: Path, slice_dir: Path, sample_id: str, basis: dict) -> int:
    """Copy the slice's full-depth counts into the sample's record files as ``full_depth_counts``
    and set ``counts_basis``; returns the number of records given counts. A record whose existing
    ``full_depth_counts`` differ raises; records not in the table (new in a rerun) get None."""
    with open(Path(slice_dir) / f"{sample_id}.full_depth_counts.tsv") as handle:
        table = {r.pop("is_id"): {k: int(v) for k, v in r.items()} for r in csv.DictReader(handle, delimiter="\t")}
    n = 0
    for suffix in RECORD_FILES:
        path = Path(records_dir) / f"{sample_id}{suffix}"
        if not path.exists():
            continue
        recs = json.loads(path.read_text())
        for rec in recs:
            counts = table.get(rec["is_id"])
            if rec.get("full_depth_counts") not in (None, counts):
                raise RuntimeError(f"{sample_id} {rec['is_id']}: full_depth_counts already set to other values")
            rec["full_depth_counts"], rec["counts_basis"] = counts, basis
            n += counts is not None
        pending = path.with_name(path.name + ".pending")
        pending.write_text(json.dumps(recs, indent=2))
        pending.replace(path)
    return n


def make_slice(sample_id: str, fastq: Path, genome_bam: Path, reference: Path, vcf: Path, table: Path | None,
               circle_dir: Path | None, partial_dir: Path | None, out_dir: Path, cap: int | None = None,
               bin_qualities: bool = False, records: Path | None = None) -> dict:
    """Write and check the evidence slice of one sample in ``out_dir``; returns its summary."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    windows = call_windows(vcf, table)
    always, by_call = junction_reads(sample_id, table, circle_dir, partial_dir)
    # The reads each record was built from: a rerun needs exactly these to give the same sequence
    if records and Path(records).exists():
        for record in json.loads(Path(records).read_text()):
            always.update(record.get("element_read_ids", []))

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
    # The site read ledger is an addition: it never fails a slice. Whether it gives back the
    # full-depth counts, and any error, go into the summary.
    ledger_error = ""
    try:
        ledger = site_read_rows(records, genome_bam, circle_dir, partial_dir, sample_id)
    except Exception as exc:
        ledger, ledger_error = [], f"{type(exc).__name__}: {exc}"
    ledger_names = {row[3] for row in ledger if row[3]}
    occurrences = defaultdict(list)  # ledger read -> (length, md5 of bases, position) of the FASTQ records so named

    # FASTQ pass: the kept records, the positions of the ledger's reads, and read statistics of the whole run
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
            if name in ledger_names:
                occurrences[name].append((len(seq), hashlib.md5(seq.encode()).digest(), len(read_lengths)))
    # A name several FASTQ records share (CLR subreads of one ZMW) stands for the one the pipeline
    # aligned: the median by (length, md5 of bases, position), as in aligner.one_read_per_zmw
    positions = {name: sorted(found)[len(found) // 2][2] for name, found in occurrences.items()}
    unplaced = ledger_names - set(positions)  # written with no position

    # Genome records of the kept reads; kept FASTQ records without a primary genome record
    # (unmapped there, or another subread of the same ZMW) become unmapped records. A FASTQ record
    # is matched to a primary record by its bases and qualities: the subreads of a ZMW share one
    # name and often one length, and only one of them (the median) was aligned.
    pending_bam = Path(os.environ.get("CYCLE_TMP") or out_dir) / f".{sample_id}.slice.unsorted.bam"
    primary: dict[str, list[str]] = defaultdict(list)
    with pysam.AlignmentFile(str(genome_bam)) as bam, pysam.AlignmentFile(str(pending_bam), "wb", template=bam) as sink:
        for read in bam.fetch(until_eof=True):
            if read.query_name not in keep or read.is_secondary:
                continue
            if binned and read.query_qualities is not None:
                read.query_qualities = pysam.qualitystring_to_array(
                    pysam.array_to_qualitystring(read.query_qualities).translate(BIN_TABLE))
            if not read.is_supplementary:
                primary[read.query_name].append(_digest([_own_strand(read)]))
            sink.write(read)
        for name, seq, qual in kept_records:
            digest = _digest([(name, seq, qual)])
            if digest in primary.get(name, []):
                primary[name].remove(digest)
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
    counts = full_depth_counts(records, genome_bam, partial_dir, sample_id)
    write_full_depth_counts(counts, out_dir / f"{sample_id}.full_depth_counts.tsv")
    ledger_path = out_dir / f"{sample_id}.site_reads.tsv.gz"
    reproduces = False
    if not ledger_error:
        try:
            write_site_reads(ledger, positions, ledger_path)
            # the ledger alone should give back every full-depth count
            reproduces = counts_from_site_reads(ledger_path) == {r["is_id"]: {f: r[f] for f in FULL_DEPTH_FIELDS} for r in counts}
        except Exception as exc:
            ledger_error = f"{type(exc).__name__}: {exc}"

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
        "site_read_rows": sum(row[2] != "record" for row in ledger),
        "site_reads_bytes": ledger_path.stat().st_size if ledger_path.exists() else 0,
        "site_reads_unplaced": len(unplaced),
        "site_reads_give_counts": reproduces,
        "site_reads_error": ledger_error,
    }
    (out_dir / f"{sample_id}.evidence.json").write_text(json.dumps(info, indent=2))
    return info

