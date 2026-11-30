"""Site read ledger: the reads behind each full-depth count, by FASTQ position, giving the counts back."""

import csv
import gzip
import json
import tempfile
import unittest
from pathlib import Path

import pysam

from cycle.evidence_slice import counts_from_site_reads, full_depth_counts, make_slice
from cycle.preprocess.aligner import one_read_per_zmw
from test_evidence_slice import SliceFixture

CIRCLE_COLUMNS = ["read_id", "sample_id", "is_uuid", "junction_type", "strand", "alignment_start", "alignment_end"]
# r1 and r2 are copies of one element (counts summed over both); r3 stands alone
CIRCLE_ROWS = [("j1", "r1", "tail_head", "+", 10, 1500), ("e0", "r1", "genome_head", "-", 0, 80),
               ("e1", "r2", "genome_head", "+", 0, 80), ("z", "r2", "tail_genome", "-", 900, 1000),
               ("e2", "r3", "tail_head_clipped", "+", 5, 1900), ("far", "r3", "multipass_circle", "+", 0, 2000),
               ("w1", "other", "tail_head", "+", 1, 2)]
POOLED = {"n_tail_head_reads": 1, "n_tail_head_clipped_reads": 0, "n_multipass_circle_reads": 0,
          "n_genome_head_reads": 2, "n_tail_genome_reads": 1}
RECORDS = [
    {"is_id": "r1", "n_copies": 2, "element_group": "G", "insertion_site": {"contig": "chr1", "pos_5p": 9150, "pos_3p": 9150},
     "circle_evidence": POOLED},
    {"is_id": "r2", "n_copies": 2, "element_group": "G", "insertion_site": {"contig": "chr1", "pos_5p": 12050, "pos_3p": 12050},
     "circle_evidence": POOLED},
    {"is_id": "r3", "n_copies": 1, "element_group": "H", "insertion_site": {"contig": "chr2", "pos_5p": 10, "pos_3p": 10},
     "circle_evidence": {"n_tail_head_reads": 0, "n_tail_head_clipped_reads": 1, "n_multipass_circle_reads": 1,
                         "n_genome_head_reads": 0, "n_tail_genome_reads": 0}},
]


def sample(tmp: Path) -> SliceFixture:
    fx = SliceFixture(tmp)
    with open(tmp / "circle" / "S" / "S_circle_reads.tsv", "w") as handle:
        handle.write("\t".join(CIRCLE_COLUMNS) + "\n")
        for read, uuid, kind, strand, start, end in CIRCLE_ROWS:
            handle.write(f"{read}\tS\t{uuid}\t{kind}\t{strand}\t{start}\t{end}\n")
    partial = tmp / "partial" / "S"
    partial.mkdir(parents=True)
    # e2 back-jumps twice on r3 (counted once), on the minus strand
    (partial / "S_partial_circle_reads.tsv").write_text(
        "read_name\tsample_id\tis_id\tcircle_start\tcircle_end\ne2\tS\tr3\t5\t60\ne2\tS\tr3\t40\t70\n")
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "r3", "LN": 500}]}
    with pysam.AlignmentFile(str(partial / "S.partial.nsorted.bam"), "wb", header=header) as bam:
        for start, flag in ((5, 16), (40, 2064), (300, 2048)):  # the + strand one is not the back-jump's
            read = pysam.AlignedSegment()
            read.query_name, read.query_sequence, read.flag = "e2", "A" * 50, flag
            read.reference_id, read.reference_start, read.cigartuples = 0, start, [(0, 50)]
            bam.write(read)
    (tmp / "S_is_records_guide.json").write_text(json.dumps(RECORDS))
    return fx


def run(fx: SliceFixture, out="out") -> dict:
    t = fx.tmp
    return make_slice("S", t / "r.fastq.gz", t / "g.bam", t / "ref.fa", t / "s.vcf", None, t / "circle" / "S",
                      t / "partial" / "S", t / out, None, False, t / "S_is_records_guide.json")


def ledger(path: Path) -> list[dict]:
    with gzip.open(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class TestSiteReadLedger(unittest.TestCase):
    def test_rows_positions_and_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = sample(Path(tmp))
            info = run(fx)
            rows = ledger(Path(tmp) / "out" / "S.site_reads.tsv.gz")
            counts = full_depth_counts(Path(tmp) / "S_is_records_guide.json", Path(tmp) / "g.bam", Path(tmp) / "partial" / "S", "S")
            back = counts_from_site_reads(Path(tmp) / "out" / "S.site_reads.tsv.gz")
            # the read one_read_per_zmw keeps of ZMW z
            one_read_per_zmw(Path(tmp) / "r.fastq.gz", Path(tmp) / "one.fastq")
            kept_z = next(lines[i + 1] for lines in [(Path(tmp) / "one.fastq").read_text().split("\n")]
                          for i in range(0, len(lines) - 1, 4) if lines[i].startswith("@z "))
        self.assertEqual((info["site_reads_give_counts"], info["site_reads_error"], info["site_reads_unplaced"]), (True, "", 0))
        self.assertEqual(back, {r["is_id"]: {k: v for k, v in r.items() if k != "is_id"} for r in counts})
        self.assertEqual(back["r1"]["n_genome_head_reads"], 2)  # summed over the copies r1 and r2
        self.assertEqual(back["r3"]["n_partial_circle_reads"], 1)
        by = {(r["is_id"], r["class"], r["read_position"]): r for r in rows}
        position = {name: i + 1 for i, (name, _, _) in reversed(list(enumerate(fx.fastq)))}
        self.assertEqual(by[("r1", "tail_head", str(position["j1"]))]["element_group"], "G")
        self.assertEqual({k: by[("r1", "tail_head", str(position["j1"]))][k] for k in ("strand", "start", "end")},
                         {"strand": "+", "start": "10", "end": "1500"})
        self.assertEqual({k: by[("r3", "partial_circle", str(position["e2"]))][k] for k in ("element_group", "strand", "start", "end")},
                         {"element_group": "", "strand": "-", "start": "5", "end": "90"})
        self.assertEqual({k: by[("r1", "site", str(position["w2"]))][k] for k in ("strand", "start", "end")},
                         {"strand": "+", "start": "9100", "end": "9200"})
        # a name three FASTQ records share stands for the one one_read_per_zmw keeps
        z_position = next(i + 1 for i, (name, seq, _) in enumerate(fx.fastq) if name == "z" and seq == kept_z)
        self.assertIn(("r2", "tail_genome", str(z_position)), by)
        self.assertFalse([r for r in rows if r["is_id"] == "other"])

    def test_the_ledger_is_never_replaced_and_equal_tables_give_equal_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = sample(Path(tmp))
            run(fx, "a")
            run(fx, "b")
            a, b = (Path(tmp) / d / "S.site_reads.tsv.gz" for d in ("a", "b"))
            self.assertEqual(a.read_bytes(), b.read_bytes())
            a.write_bytes(gzip.compress(b"is_id\n"))
            info = run(fx, "a")
        self.assertEqual(info["site_reads_give_counts"], False)
        self.assertIn("never replaced", info["site_reads_error"])

    def test_a_ledger_that_cannot_be_built_does_not_fail_the_slice(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = sample(Path(tmp))
            reads = Path(tmp) / "circle" / "S" / "S_circle_reads.tsv"
            reads.write_text(reads.read_text().replace("\t10\t1500", "\tten\t1500"))  # only the ledger reads these columns
            info = run(fx)
        self.assertTrue(info["site_reads_error"])
        self.assertTrue(info["cram_md5"])


if __name__ == "__main__":
    unittest.main()
