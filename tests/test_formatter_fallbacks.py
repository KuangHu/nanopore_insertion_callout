"""Every formatter step that fails or times out is written into the record, with what was used instead."""

import csv
import json
import random
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pysam

from cycle.is_formatter.config import DEFAULT_ASSEMBLY_TIMEOUT
from cycle.is_formatter.formatter import ISFormatter

REAL_RUN = subprocess.run
RNG = random.Random(20261128)


def rand_seq(n):
    return "".join(RNG.choice("ACGT") for _ in range(n))


def write_bam(path, reference, length, reads):
    """reads: (name, sequence, cigartuples), all at position 0 with MAPQ 60."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": reference, "LN": length}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for name, seq, cigar in reads:
            read = pysam.AlignedSegment()
            read.query_name, read.query_sequence, read.flag = name, seq, 0
            read.reference_id, read.reference_start, read.mapping_quality = 0, 0, 60
            read.cigartuples = cigar
            read.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            bam.write(read)
    pysam.index(str(path))


def overlap_times_out(cmd, *args, **kwargs):
    if Path(str(cmd[0])).name == "minimap2" and "ava-ont" in cmd:
        raise subprocess.TimeoutExpired(cmd, kwargs.get("timeout"))
    return REAL_RUN(cmd, *args, **kwargs)


class TestFallbacksInRecords(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_assembly_timeout_is_recorded_with_the_read_used_instead(self):
        for tool in ("minimap2", "miniasm"):
            if not shutil.which(tool):
                self.skipTest(f"{tool} is required")
        consensus, up, down = rand_seq(400), rand_seq(80), rand_seq(80)
        circle = self.root / "circle" / "S"
        circle.mkdir(parents=True)
        with open(circle / "S_circle_summary.tsv", "w", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t")
            writer.writerow(["is_uuid", "chrom", "start", "end", "family", "subfamily", "consensus_length",
                             "consensus", "n_tail_head_reads", "n_genome_head_reads", "n_tail_genome_reads",
                             "n_total_mapped", "example_th_read"])
            writer.writerow(["locus", "chr1", 1000, 1000, "Sniffles2_INS", "S", 400, consensus, 1, 0, 0, 3, ""])
        molecule = up + consensus + down
        write_bam(circle / "S.circle.sorted.bam", "locus__th__j400", 800,
                  [(f"read{i}", molecule, [(4, 80), (0, len(molecule) - 160), (4, 80)]) for i in range(3)])
        formatter = ISFormatter(output_dir=str(self.root / "formatter"), threads=1)
        with patch("cycle.is_formatter.formatter.subprocess.run", side_effect=overlap_times_out):
            out = formatter.run_sample(circle_dir=circle, sample_id="S")
        record = json.loads((out / "S_is_records.json").read_text())[0]
        self.assertNotEqual(record["assembly_method"], "assembly")
        self.assertEqual(record["fallbacks"][0],
                         f"assembly: minimap2 overlap timed out after {DEFAULT_ASSEMBLY_TIMEOUT} s")
        with open(out / "S_is_records.tsv") as fh:
            row = next(csv.DictReader(fh, delimiter="\t"))
        self.assertTrue(row["fallbacks"].startswith("assembly: minimap2 overlap timed out"))

    def test_every_timeout_locating_the_element_is_recorded(self):
        for tool in ("minimap2", "miniasm"):
            if not shutil.which(tool):
                self.skipTest(f"{tool} is required")
        consensus, up, down = rand_seq(400), rand_seq(80), rand_seq(80)
        circle = self.root / "circle" / "S"
        circle.mkdir(parents=True)
        with open(circle / "S_circle_summary.tsv", "w", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t")
            writer.writerow(["is_uuid", "chrom", "start", "end", "family", "subfamily", "consensus_length",
                             "consensus", "n_tail_head_reads", "n_genome_head_reads", "n_tail_genome_reads",
                             "n_total_mapped", "example_th_read"])
            writer.writerow(["locus", "chr1", 1000, 1000, "Sniffles2_INS", "S", 400, consensus, 1, 0, 0, 3, ""])
        molecule = up + consensus + down
        write_bam(circle / "S.circle.sorted.bam", "locus__th__j400", 800,
                  [(f"read{i}", molecule, [(4, 80), (0, len(molecule) - 160), (4, 80)]) for i in range(3)])
        calls = []

        def locate_times_out(cmd, *args, **kwargs):
            if Path(str(cmd[0])).name == "minimap2" and "-a" in cmd:
                calls.append(cmd)
                raise subprocess.TimeoutExpired(cmd, kwargs.get("timeout"))
            return REAL_RUN(cmd, *args, **kwargs)

        formatter = ISFormatter(output_dir=str(self.root / "formatter"), threads=1)
        with patch("cycle.is_formatter.formatter.subprocess.run", side_effect=locate_times_out):
            out = formatter.run_sample(circle_dir=circle, sample_id="S")
        record = json.loads((out / "S_is_records.json").read_text())[0]
        timeouts = [f for f in record["fallbacks"] if "timed out" in f]
        self.assertGreater(len(calls), 0)
        self.assertEqual(timeouts,
                         [f"locating the element: minimap2 timed out after {DEFAULT_ASSEMBLY_TIMEOUT} s"] * len(calls))
        self.assertEqual(record["assembly_method"], "called_consensus")


if __name__ == "__main__":
    unittest.main()
