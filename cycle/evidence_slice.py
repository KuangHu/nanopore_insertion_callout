"""Evidence slice: the reads of one sample that the calls and records depend on.

Production reads and BAMs are deleted after a batch, so each sample keeps a slice
from which every step after Sniffles can be rerun:

  <sample>.evidence.fastq.gz   reads, as in the downloaded FASTQ (same order, all
                               records of a name), that
                               - align within FLANK bp of an insertion or breakend call
                                 (Sniffles INS/DUP/BND, both breakend ends, and the
                                 table's split-read calls), or
                               - map to an element: to the circle baits ([element][element])
                                 or to the partial-circle element references. These reads
                                 can sit on resident copies anywhere in the genome, far
                                 from any call, and the circle and partial-circle steps
                                 count them.
  <sample>.evidence.genome.bam the genome alignments inside the call windows (+ .bai)
  <sample>.evidence.json       window list and read and byte counts
"""

from __future__ import annotations

import csv
import gzip
import json
import re
import subprocess
from pathlib import Path

import pysam

FLANK = 5000
MATE = re.compile(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]")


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


def make_slice(sample_id: str, fastq: Path, genome_bam: Path, vcf: Path, table: Path | None,
               element_bams: list[Path], out_dir: Path) -> dict:
    """Write the evidence slice of one sample into ``out_dir``; returns the counts."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    windows = call_windows(vcf, table)

    window_reads: set[str] = set()
    bed = out_dir / f".{sample_id}.windows.bed"
    bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, spans in windows.items() for s, e in spans))
    with pysam.AlignmentFile(str(genome_bam)) as bam:
        lengths = dict(zip(bam.references, bam.lengths))
        for contig, spans in windows.items():
            if contig not in lengths:
                continue
            for start, end in spans:
                for read in bam.fetch(contig, start, min(end, lengths[contig])):
                    window_reads.add(read.query_name)
    genome_slice = out_dir / f"{sample_id}.evidence.genome.bam"
    pending = genome_slice.with_name(f".{genome_slice.name}.pending")
    # samtools refuses an empty region list: a sample without calls keeps the header only
    regions = ["-M", "-L", str(bed)] if windows else ["-H"]
    subprocess.run(["samtools", "view", "-b", *regions, "-o", str(pending), str(genome_bam)], check=True)
    pending.replace(genome_slice)
    subprocess.run(["samtools", "index", str(genome_slice)], check=True)
    bed.unlink()

    element_reads: set[str] = set()
    for path in element_bams:
        with pysam.AlignmentFile(str(path), check_sq=False) as bam:
            for read in bam.fetch(until_eof=True):
                if not read.is_unmapped:
                    element_reads.add(read.query_name)

    keep = window_reads | element_reads
    reads = out_dir / f"{sample_id}.evidence.fastq.gz"
    pending = reads.with_name(f".{reads.name}.pending")
    n_in = n_out = 0
    opener = gzip.open if str(fastq).endswith(".gz") else open
    with opener(fastq, "rt") as source, gzip.open(pending, "wt", compresslevel=6) as sink:
        while True:
            record = [source.readline() for _ in range(4)]
            if not record[0]:
                break
            n_in += 1
            if record[0][1:].split(None, 1)[0] in keep:
                sink.writelines(record)
                n_out += 1
    pending.replace(reads)

    info = {
        "sample_id": sample_id,
        "flank": FLANK,
        "n_windows": sum(len(s) for s in windows.values()),
        "window_bp": sum(e - s for spans in windows.values() for s, e in spans),
        "n_window_reads": len(window_reads),
        "n_element_reads": len(element_reads),
        "n_element_reads_outside_windows": len(element_reads - window_reads),
        "n_fastq_records_in": n_in,
        "n_fastq_records_kept": n_out,
        "fastq_bytes_in": Path(fastq).stat().st_size,
        "slice_fastq_bytes": reads.stat().st_size,
        "slice_genome_bam_bytes": genome_slice.stat().st_size,
    }
    (out_dir / f"{sample_id}.evidence.json").write_text(json.dumps(info, indent=2))
    return info
