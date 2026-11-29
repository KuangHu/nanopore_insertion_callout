"""A record is built from at most MAX_ELEMENT_READS of its reads, the ones with the lowest name hash."""

import csv
import hashlib
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pysam

from cycle.is_formatter.formatter import ISFormatter

REAL_RUN = subprocess.run


def no_assembly(cmd, *args, **kwargs):
    if Path(str(cmd[0])).name == "minimap2" and "ava-ont" in cmd:
        return subprocess.CompletedProcess(cmd, 1, b"", b"no assembly in this test")
    return REAL_RUN(cmd, *args, **kwargs)


class TestElementReadCap(unittest.TestCase):
    def test_the_lowest_hash_reads_are_used_and_named(self):
        if not shutil.which("minimap2"):
            self.skipTest("minimap2 is required")
        consensus = "ACGT" * 100
        names = [f"read{i}" for i in range(8)]
        with tempfile.TemporaryDirectory() as tmp:
            circle = Path(tmp) / "circle" / "S"
            circle.mkdir(parents=True)
            with open(circle / "S_circle_summary.tsv", "w", newline="") as fh:
                writer = csv.writer(fh, delimiter="\t")
                writer.writerow(["is_uuid", "chrom", "start", "end", "consensus", "n_tail_head_reads",
                                 "n_genome_head_reads", "n_tail_genome_reads", "support_read_ids"])
                writer.writerow(["locus", "chr1", 1000, 1000, consensus, 0, 0, 0, ",".join(names)])
            header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "locus__th__j400", "LN": 800}]}
            with pysam.AlignmentFile(str(circle / "S.circle.sorted.bam"), "wb", header=header) as bam:
                for name in names:
                    read = pysam.AlignedSegment()
                    read.query_name, read.query_sequence, read.flag = name, "C" * 50 + consensus + "G" * 50, 0
                    read.reference_id, read.reference_start, read.mapping_quality = 0, 0, 60
                    read.cigartuples = [(4, 50), (0, 400), (4, 50)]
                    read.query_qualities = pysam.qualitystring_to_array("I" * 500)
                    bam.write(read)
            pysam.index(str(circle / "S.circle.sorted.bam"))
            formatter = ISFormatter(output_dir=str(Path(tmp) / "formatter"), threads=1)
            with patch("cycle.is_formatter.formatter.MAX_ELEMENT_READS", 3), \
                    patch("cycle.is_formatter.formatter.subprocess.run", side_effect=no_assembly):
                out = formatter.run_sample(circle_dir=circle, sample_id="S")
            record = json.loads((out / "S_is_records.json").read_text())[0]
        lowest = sorted(sorted(names, key=lambda n: hashlib.md5(n.encode()).hexdigest())[:3])
        self.assertEqual(record["element_read_ids"], lowest)
        self.assertEqual(record["n_element_reads"], 3)


if __name__ == "__main__":
    unittest.main()
