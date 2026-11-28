"""Evidence slices: reads near calls and reads on elements, nothing else."""

import gzip
import json
import tempfile
import unittest
from pathlib import Path

import pysam

from cycle.evidence_slice import call_windows, make_slice

VCF = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10000\ti1\tN\t<INS>\t60\tPASS\tSVTYPE=INS;SVLEN=1500
chr1\t13000\ti2\tN\t<INS>\t60\tPASS\tSVTYPE=INS;SVLEN=900
chr1\t40000\tb1\tN\tN]chr1:70000]\t60\tPASS\tSVTYPE=BND
chr1\t50000\td1\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=51000
"""


def write_bam(path, reads, header):
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for name, contig, start in reads:
            read = pysam.AlignedSegment()
            read.query_name, read.query_sequence = name, "A" * 100
            read.reference_id = 0 if contig is not None else -1
            read.reference_start = start if contig is not None else -1
            read.flag = 0 if contig is not None else 4
            read.mapping_quality = 60
            read.cigartuples = [(0, 100)] if contig is not None else None
            bam.write(read)


class TestEvidenceSlice(unittest.TestCase):
    def test_windows_merge_and_take_both_breakend_ends(self):
        with tempfile.TemporaryDirectory() as tmp:
            vcf = Path(tmp) / "s.vcf"
            vcf.write_text(VCF)
            windows = call_windows(vcf, None)
        self.assertEqual(windows["chr1"], [(5000, 18000), (35000, 45000), (65000, 75000)])

    def test_slice_keeps_window_and_element_reads_in_file_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "s.vcf").write_text(VCF)
            genome = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100000}]}
            write_bam(tmp / "g.bam", [("near", "chr1", 9000), ("del", "chr1", 50500), ("mate", "chr1", 69000),
                                      ("far", "chr1", 90000)], genome)
            pysam.index(str(tmp / "g.bam"))
            write_bam(tmp / "c.bam", [("circle", "bait", 10), ("unmapped", None, None)],
                      {"HD": {"VN": "1.6"}, "SQ": [{"SN": "bait", "LN": 3000}]})
            names = ["far", "circle", "near", "near", "unmapped", "mate", "del"]  # "near": two subreads
            with gzip.open(tmp / "r.fastq.gz", "wt") as handle:
                handle.write("".join(f"@{n} x\nACGT\n+\n!!!!\n" for n in names))
            info = make_slice("S", tmp / "r.fastq.gz", tmp / "g.bam", tmp / "s.vcf", None, [tmp / "c.bam"], tmp / "out")
            with gzip.open(tmp / "out" / "S.evidence.fastq.gz", "rt") as handle:
                kept = [line[1:].split()[0] for i, line in enumerate(handle) if i % 4 == 0]
            self.assertTrue((tmp / "out" / "S.evidence.genome.bam.bai").exists())
            saved = json.loads((tmp / "out" / "S.evidence.json").read_text())
        self.assertEqual(kept, ["circle", "near", "near", "mate"])
        self.assertEqual((info["n_window_reads"], info["n_element_reads"], info["n_fastq_records_kept"]), (2, 1, 4))
        self.assertEqual(saved["n_element_reads_outside_windows"], 1)

    def test_sample_without_calls_keeps_element_reads_and_an_empty_genome_bam(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "s.vcf").write_text(VCF.split("chr1")[0])
            genome = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100000}]}
            write_bam(tmp / "g.bam", [("near", "chr1", 9000)], genome)
            pysam.index(str(tmp / "g.bam"))
            write_bam(tmp / "c.bam", [("circle", "bait", 10)], {"HD": {"VN": "1.6"}, "SQ": [{"SN": "bait", "LN": 3000}]})
            with gzip.open(tmp / "r.fastq.gz", "wt") as handle:
                handle.write("".join(f"@{n}\nACGT\n+\n!!!!\n" for n in ("near", "circle")))
            info = make_slice("S", tmp / "r.fastq.gz", tmp / "g.bam", tmp / "s.vcf", None, [tmp / "c.bam"], tmp / "out")
            with pysam.AlignmentFile(str(tmp / "out" / "S.evidence.genome.bam")) as bam:
                self.assertEqual(sum(1 for _ in bam.fetch(until_eof=True)), 0)
        self.assertEqual((info["n_windows"], info["n_fastq_records_kept"]), (0, 1))


if __name__ == "__main__":
    unittest.main()
