"""CLR runs: one read per ZMW before alignment, one call per site after Sniffles."""

import gzip
import itertools
import json
import random
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cycle.circle_detect.circle_finder import CircleFinder
from cycle.partial_circle.detector import PartialCircleDetector
from cycle.preprocess.aligner import one_read_per_zmw, zmw_key
from cycle.preprocess.sniffles_runner import SnifflesRunner


def fastq(records):
    return "".join(f"@{name}\n{seq}\n+\n{'!' * len(seq)}\n" for name, seq in records)


class TestOneReadPerZmw(unittest.TestCase):
    def test_zmw_from_sra_spot_and_pacbio_name(self):
        self.assertEqual(zmw_key("@SRR7818938.198 /3\n"), "SRR7818938.198")
        self.assertEqual(zmw_key("@SRR1.5 m54006_170101_000000/4194/0_1200\n"), "m54006_170101_000000/4194")
        self.assertEqual(zmw_key("@m54006_170101_000000/4194/1300_2500\n"), "m54006_170101_000000/4194")

    def test_keeps_the_median_length_subread_of_each_zmw(self):
        # ZMW SRR1.2: a partial first pass (30), full passes (60, 70) and a missed adapter (160)
        records = [("SRR1.1 /1", "A" * 50), ("SRR1.2 /1", "C" * 30), ("SRR1.2 /3", "G" * 160),
                   ("SRR1.2 /5", "T" * 60), ("SRR1.2 /7", "A" * 70), ("SRR1.3 /1", "A" * 10),
                   ("SRR1.4 /1", "C" * 40), ("SRR1.4 /3", "G" * 20)]
        with tempfile.TemporaryDirectory() as tmp:
            source, out = Path(tmp) / "r.fastq.gz", Path(tmp) / "out.fastq"
            with gzip.open(source, "wt") as handle:
                handle.write(fastq(records))
            self.assertEqual(one_read_per_zmw(source, out), (8, 4))
            lines = out.read_text().splitlines()
        # the upper middle of an even count: 70 of (30, 60, 70, 160), the longer of two subreads
        self.assertEqual([lines[i] for i in range(0, 16, 4)], ["@SRR1.1 /1", "@SRR1.2 /7", "@SRR1.3 /1", "@SRR1.4 /1"])
        self.assertEqual((lines[5], lines[13]), ("A" * 70, "C" * 40))

    def test_same_choice_whatever_the_read_order(self):
        """Subreads of a ZMW apart (as in a FASTQ given back from an evidence slice), two of equal length."""
        records = [("SRR1.1 /1", "A" * 50), ("SRR1.2 /1", "C" * 30), ("SRR1.2 /3", "G" * 80),
                   ("SRR1.2 /5", "T" * 80), ("SRR1.3 /1", "A" * 10)]
        kept = set()
        with tempfile.TemporaryDirectory() as tmp:
            source, out = Path(tmp) / "r.fastq", Path(tmp) / "out.fastq"
            for order in itertools.permutations(records):
                source.write_text(fastq(order))
                self.assertEqual(one_read_per_zmw(source, out), (5, 3))
                kept.add(frozenset(out.read_text().split("@")[1:]))
        self.assertEqual(len(kept), 1)

    def test_nothing_written_when_every_zmw_has_one_read(self):
        with tempfile.TemporaryDirectory() as tmp:
            source, out = Path(tmp) / "r.fastq", Path(tmp) / "out.fastq"
            source.write_text(fastq([("SRR1.1", "A" * 50), ("SRR1.2", "C" * 30)]))
            self.assertEqual(one_read_per_zmw(source, out), (2, 2))
            self.assertFalse(out.exists())


class TestOneReadPerZmwMapped(unittest.TestCase):
    """The circle and partial-circle steps map the median-length subread of each ZMW of a PacBio run, as the
    genome alignment of CLR runs does, and every read of other runs."""

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        rng = random.Random(5)
        self.element = "".join(rng.choice("ACGT") for _ in range(400))
        self.fastq = self.root / "S.fastq.gz"
        with gzip.open(self.fastq, "wt") as handle:
            handle.write(fastq([("S.7", self.element[:300]), ("S.7", self.element), ("S.8", self.element[:200]),
                                ("S.7", self.element[:350])]))

    @staticmethod
    def names(path):
        lines = Path(path).read_text().splitlines()
        return sorted((lines[i][1:], len(lines[i + 1])) for i in range(0, len(lines), 4))

    def circle_mapped(self, platform):
        table = self.root / "S.table.txt"
        table.write_text("UUID\tChrom\tStart\tEnd\tFamily\tSubfamily\tConsensus\n"
                         f"u1\tchr1\t5000\t5000\tIS110\tNA\t{self.element}\n")
        mapped = []
        with patch("shutil.which", return_value="fake"):
            finder = CircleFinder(output_dir=str(self.root / f"circle_{platform}"))
        with patch.object(CircleFinder, "_map_reads", side_effect=lambda reads, *a: mapped.append(
                self.names(reads) if not str(reads).endswith(".gz") else "all reads")):
            finder.run_sample(table, "S", self.fastq, platform=platform)
        return mapped[0]

    def partial_mapped(self, platform):
        records = self.root / "S_is_records_guide.json"
        records.write_text(json.dumps([{"is_id": "IS1", "is_element": {"sequence": self.element}}]))
        mapped = []
        with patch("shutil.which", return_value="fake"):
            detector = PartialCircleDetector(output_dir=str(self.root / f"partial_{platform}"))
        with patch.object(PartialCircleDetector, "_map_reads", side_effect=lambda reads, *a: mapped.append(
                self.names(reads) if not str(reads).endswith(".gz") else "all reads")):
            detector.run_sample(records, "S", self.fastq, platform=platform)
        return mapped[0]

    def test_pacbio_runs_map_one_read_per_zmw(self):
        for mapped in (self.circle_mapped("PACBIO_SMRT"), self.partial_mapped("PACBIO_SMRT")):
            self.assertEqual(mapped, [("S.7", 350), ("S.8", 200)])

    def test_other_runs_map_every_read(self):
        for mapped in (self.circle_mapped("OXFORD_NANOPORE"), self.partial_mapped("OXFORD_NANOPORE")):
            self.assertEqual(mapped, "all reads")


def call(chrom, start, support):
    return {"Chrom": chrom, "Start": start, "Support": support, "Sequence": "ACGT"}


class TestMergeNearby(unittest.TestCase):
    def test_best_supported_call_of_a_site_is_kept(self):
        calls = [call("c1", 1000, 3), call("c1", 1004, 9), call("c1", 1012, 2), call("c1", 1500, 4), call("c2", 1003, 1)]
        kept = SnifflesRunner._merge_nearby(calls)
        self.assertEqual([(c["Chrom"], c["Start"]) for c in kept], [("c1", 1004), ("c1", 1500), ("c2", 1003)])

    def test_calls_further_apart_stay(self):
        calls = [call("c1", 1000, 3), call("c1", 1011, 9)]
        self.assertEqual(len(SnifflesRunner._merge_nearby(calls)), 2)


if __name__ == "__main__":
    unittest.main()
