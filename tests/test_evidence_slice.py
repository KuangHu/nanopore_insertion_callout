"""Evidence slices: junction reads always, other reads capped, one checked CRAM; deletion guarded."""

import csv
import gzip
import hashlib
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pysam

import json

from cycle.evidence_slice import attach_counts, call_windows, full_depth_counts, make_slice, restore_fastq

ROOT = Path(__file__).resolve().parents[1]
RNG = random.Random(3)
REF = "".join(RNG.choice("ACGT") for _ in range(100000))
VCF = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10000\ti1\tN\t<INS>\t60\tPASS\tSVTYPE=INS;SVLEN=1500
chr1\t13000\ti2\tN\t<INS>\t60\tPASS\tSVTYPE=INS;SVLEN=900
chr1\t40000\tb1\tN\tN]chr1:70000]\t60\tPASS\tSVTYPE=BND
chr1\t50000\td1\tN\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=51000
"""
# name, genome position (None: unmapped in the genome), length
GENOME_READS = [("w1", 9000, 100), ("w2", 9100, 100), ("w3", 9200, 100), ("w4", 9300, 100), ("z", 12000, 100),
                ("j1", 70000, 100), ("far", 90000, 100), ("u", None, 100)]


def quality(n, seed):
    rng = random.Random(seed)
    return "".join(chr(33 + rng.randint(2, 40)) for _ in range(n))


class SliceFixture:
    def __init__(self, tmp: Path, preset="map-ont", vcf=VCF):
        self.tmp = tmp
        (tmp / "ref.fa").write_text(f">chr1\n{REF}\n")
        pysam.faidx(str(tmp / "ref.fa"))
        (tmp / "s.vcf").write_text(vcf)
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(REF)}],
                  "PG": [{"ID": "minimap2", "PN": "minimap2", "CL": f"minimap2 -a -x {preset} ref.fa r.fq"}]}
        self.fastq = []
        with pysam.AlignmentFile(str(tmp / "g.bam"), "wb", header=header) as bam:
            for i, (name, pos, n) in enumerate(GENOME_READS):
                seq = REF[pos:pos + n] if pos is not None else REF[500:500 + n]
                qual = quality(n, i)
                read = pysam.AlignedSegment()
                read.query_name, read.query_sequence = name, seq
                read.query_qualities = pysam.qualitystring_to_array(qual)
                if pos is None:
                    read.flag, read.reference_id, read.reference_start = 4, -1, -1
                else:
                    read.flag, read.reference_id, read.reference_start = 0, 0, pos
                    read.mapping_quality, read.cigartuples = 60, [(0, n)]
                bam.write(read)
                self.fastq.append((name, seq, qual))
        pysam.index(str(tmp / "g.bam"))
        # another subread of ZMW "z", not in the genome BAM; element-only reads e0..e2
        self.fastq.insert(5, ("z", REF[20000:20060], quality(60, 99)))
        self.fastq.insert(6, ("z", REF[21000:21070], quality(70, 98)))
        for k in range(3):
            self.fastq.append((f"e{k}", REF[30000 + k * 100:30080 + k * 100], quality(80, 50 + k)))
        with gzip.open(tmp / "r.fastq.gz", "wt") as handle:
            handle.write("".join(f"@{n} c\n{s}\n+\n{q}\n" for n, s, q in self.fastq))
        circle = tmp / "circle" / "S"
        circle.mkdir(parents=True)
        with open(circle / "S_circle_reads.tsv", "w") as handle:
            handle.write("read_id\tsample_id\tjunction_type\nj1\tS\ttail_head\n")
        bait = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "u1__th__j1000", "LN": 2000}]}
        with pysam.AlignmentFile(str(circle / "S.circle.sorted.bam"), "wb", header=bait) as bam:
            for k in range(3):
                read = pysam.AlignedSegment()
                read.query_name, read.query_sequence, read.flag = f"e{k}", "A" * 80, 0
                read.reference_id, read.reference_start, read.cigartuples = 0, 10, [(0, 80)]
                bam.write(read)

    def run(self, cap=None, bin_qualities=False, out="out"):
        t = self.tmp
        return make_slice("S", t / "r.fastq.gz", t / "g.bam", t / "ref.fa", t / "s.vcf", None, t / "circle" / "S", None,
                          t / out, cap, bin_qualities)

    def restored(self, out="out"):
        fastq = self.tmp / "restored.fastq"
        subprocess.run([sys.executable, str(ROOT / "scripts" / "slice_to_fastq.py"), str(self.tmp / out / "S.evidence.cram"),
                        str(fastq)], check=True, capture_output=True)
        text = fastq.read_text().split("\n")
        return sorted((text[i][1:].split()[0], text[i + 1], text[i + 3]) for i in range(0, len(text) - 3, 4))


class TestEvidenceSlice(unittest.TestCase):
    def test_windows_merge_and_take_both_breakend_ends(self):
        with tempfile.TemporaryDirectory() as tmp:
            vcf = Path(tmp) / "s.vcf"
            vcf.write_text(VCF)
            windows = call_windows(vcf, None)
        self.assertEqual(windows["chr1"], [(5000, 18000), (35000, 45000), (65000, 75000)])

    def test_uncapped_slice_gives_back_every_kept_read_exactly(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = SliceFixture(Path(tmp))
            info = fx.run()
            restored = fx.restored()
            vcf_kept = (Path(tmp) / "out" / "S.sniffles.vcf.gz").exists()
        # w1-w4 and z (both subreads) in a window, j1 a junction read, e0-e2 element reads; not far, not u
        self.assertEqual(restored, sorted(r for r in fx.fastq if r[0] not in ("far", "u")))
        self.assertEqual(info["n_records_kept"], 11)
        self.assertEqual((info["preset"], info["n_reads"], info["read_n50"]), ("map-ont", 13, 100))
        self.assertTrue(vcf_kept)

    def test_a_subread_as_long_as_the_aligned_one_is_kept(self):
        # The subreads of a ZMW share one name and can share a length; only one of them was aligned
        with tempfile.TemporaryDirectory() as tmp:
            fx = SliceFixture(Path(tmp))
            fx.fastq.insert(4, ("z", REF[22000:22100], quality(100, 97)))
            with gzip.open(Path(tmp) / "r.fastq.gz", "wt") as handle:
                handle.write("".join(f"@{n} c\n{s}\n+\n{q}\n" for n, s, q in fx.fastq))
            fx.run()
            restored = fx.restored()
        self.assertEqual(restored, sorted(r for r in fx.fastq if r[0] not in ("far", "u")))

    def test_cap_keeps_junction_reads_and_at_most_cap_others(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = SliceFixture(Path(tmp))
            info = fx.run(cap=2)
            names = [n for n, _, _ in fx.restored()]
        self.assertIn("j1", names)
        self.assertEqual(info["n_window_reads_kept"], 2)  # window 5000-18000 holds w1-w4 and z
        self.assertEqual(info["n_element_reads_kept"], 2)

    def test_boundary_reads_are_capped_per_call_and_junction_reads_kept(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = SliceFixture(Path(tmp))
            (Path(tmp) / "circle" / "S" / "S_circle_reads.tsv").write_text(
                "read_id\tsample_id\tis_uuid\tjunction_type\nj1\tS\tc1\ttail_head\n"
                "far\tS\tc1\tgenome_head\nu\tS\tc1\ttail_genome\n")
            whole = fx.run()
            all_names = {n for n, _, _ in fx.restored()}
            capped = fx.run(cap=1, out="capped")
            capped_names = {n for n, _, _ in fx.restored(out="capped")}
        self.assertTrue({"j1", "far", "u"} <= all_names)
        self.assertEqual((whole["n_junction_reads"], whole["n_boundary_reads"], whole["n_boundary_reads_kept"]), (1, 2, 2))
        self.assertIn("j1", capped_names)
        self.assertEqual(len(capped_names & {"far", "u"}), 1)
        self.assertEqual(capped["n_boundary_reads_kept"], 1)

    def test_nanopore_qualities_are_binned_and_pacbio_left_alone(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = SliceFixture(Path(tmp))
            fx.run(bin_qualities=True)
            values = {c for _, _, q in fx.restored() for c in q}
        self.assertTrue(values <= {chr(33 + v) for v in (3, 8, 13, 18, 23, 28, 35, 45)})
        with tempfile.TemporaryDirectory() as tmp:
            fx = SliceFixture(Path(tmp), preset="map-pb")
            info = fx.run(bin_qualities=True)
            restored = fx.restored()
        self.assertFalse(info["qualities_binned"])
        self.assertEqual(restored, sorted(r for r in fx.fastq if r[0] not in ("far", "u")))

    def test_sample_without_calls_keeps_its_junction_and_element_reads(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = SliceFixture(Path(tmp), vcf=VCF.split("chr1\t")[0])
            info = fx.run()
        self.assertEqual((info["n_windows"], info["n_records_kept"]), (0, 4))  # j1, e0-e2

    def test_deletion_needs_a_checked_slice(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            fx = SliceFixture(tmp)
            for d in ("fq", "align", "partial"):
                (tmp / d).mkdir()
            (tmp / "fq" / "S.fastq.gz").write_text("x")
            (tmp / "align" / "S.sorted.bam").write_text("x")
            (tmp / "samples.tsv").write_text("srr_accession\nS\n")
            slices = tmp / "slices"
            fx.run(out="slices/S")
            cmd = [sys.executable, str(ROOT / "scripts" / "delete_sample_reads.py"), "--sample-list", str(tmp / "samples.tsv"),
                   "--slice-dir", str(slices), "--fastq-dir", str(tmp / "fq"), "--align-dir", str(tmp / "align"),
                   "--circle-dir", str(tmp / "circle"), "--partial-dir", str(tmp / "partial")]
            no_marker = subprocess.run(cmd, capture_output=True, text=True)
            kept = (tmp / "fq" / "S.fastq.gz").exists()
            (slices / "S" / "SLICE_OK").write_text("0" * 32 + "\n")
            wrong_md5 = subprocess.run(cmd, capture_output=True, text=True)
            kept_again = (tmp / "fq" / "S.fastq.gz").exists()
            (slices / "S" / "SLICE_OK").write_text(hashlib.md5((slices / "S" / "S.evidence.cram").read_bytes()).hexdigest())
            done = subprocess.run(cmd, capture_output=True, text=True)
            gone = [not (tmp / p).exists() for p in ("fq/S.fastq.gz", "align/S.sorted.bam", "circle/S/S.circle.sorted.bam")]
            slice_kept = (slices / "S" / "S.evidence.cram").exists()
            log = list(csv.DictReader(open(slices / "deletion_log.tsv"), delimiter="\t"))
        self.assertEqual((no_marker.returncode, kept), (1, True))
        self.assertEqual((wrong_md5.returncode, kept_again), (1, True))
        self.assertEqual((done.returncode, gone, slice_kept), (0, [True, True, True], True), done.stderr)
        self.assertEqual([r["action"] for r in log][:2], ["kept", "kept"])


def site_bam(path: Path):
    """Reads over chr1:1000: e through it with no indel, i with a 60 bp insertion at it, s short of
    the flanks, x secondary, p supplementary; f elsewhere."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 5000}]}
    reads = [("e", 800, [(0, 500)], 0), ("i", 800, [(0, 200), (1, 60), (0, 300)], 0), ("x", 800, [(0, 500)], 256),
             ("p", 800, [(0, 500)], 2048), ("s", 950, [(0, 120)], 0), ("f", 3000, [(0, 300)], 0)]
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for name, pos, cigar, flag in reads:
            read = pysam.AlignedSegment()
            n = sum(length for op, length in cigar if op in (0, 1))
            read.query_name, read.query_sequence, read.flag = name, "A" * n, flag
            read.reference_id, read.reference_start, read.mapping_quality, read.cigartuples = 0, pos, 60, cigar
            bam.write(read)
    pysam.index(str(path))


RECORD = {"is_id": "r1", "insertion_site": {"contig": "chr1", "pos_5p": 1000, "pos_3p": 1000},
          "circle_evidence": {"n_tail_head_reads": 3, "n_tail_head_clipped_reads": 1, "n_multipass_circle_reads": 2,
                              "n_genome_head_reads": 40, "n_tail_genome_reads": 38}}



class TestElementReads(unittest.TestCase):
    def test_reads_a_record_was_built_from_are_kept_whatever_the_cap(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = SliceFixture(Path(tmp))
            records = Path(tmp) / "S_is_records_guide.json"
            records.write_text(json.dumps([{**RECORD, "element_read_ids": ["far"]}]))
            make_slice("S", fx.tmp / "r.fastq.gz", fx.tmp / "g.bam", fx.tmp / "ref.fa", fx.tmp / "s.vcf", None,
                       fx.tmp / "circle" / "S", None, fx.tmp / "out", 0, False, records)
            names = {r[0] for r in fx.restored()}
        self.assertIn("far", names)
        self.assertNotIn("u", names)

class TestRestore(unittest.TestCase):
    def test_reverse_strand_reads_with_ambiguity_codes_come_back_as_sequenced(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "r.bam"
            header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
            with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
                read = pysam.AlignedSegment()
                read.query_name, read.flag, read.reference_id, read.reference_start = "r", 16, 0, 10
                read.query_sequence, read.cigartuples = "ACGTRYKMSWBDHVN", [(0, 15)]  # stored reverse-complemented
                read.query_qualities = pysam.qualitystring_to_array("ABCDEFGHIJKLMNO")
                bam.write(read)
            restored = list(restore_fastq(path))
        self.assertEqual(restored, [("r", "NBDHVWSKMRYACGT", "ONMLKJIHGFEDCBA")])


class TestFullDepthCounts(unittest.TestCase):
    def test_counts_as_called_plus_partial_circle_site_depth_and_empty_site_reads(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            site_bam(tmp / "g.bam")
            (tmp / "S_is_records_guide.json").write_text(json.dumps([RECORD]))
            (tmp / "S_partial_circle_reads.tsv").write_text("read_name\tis_id\nq1\tr1\nq2\tr1\nq1\tr1\nq3\tother\n")
            rows = full_depth_counts(tmp / "S_is_records_guide.json", tmp / "g.bam", tmp, "S")
        self.assertEqual(rows, [{"is_id": "r1", "n_tail_head_reads": 3, "n_tail_head_clipped_reads": 1,
                                 "n_multipass_circle_reads": 2, "n_genome_head_reads": 40, "n_tail_genome_reads": 38,
                                 "n_partial_circle_reads": 2, "site_depth": 3, "n_empty_site_reads": 1}])

    def test_rerun_records_get_the_full_counts_and_are_marked_capped_and_full_counts_never_change(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "slice").mkdir()
            (tmp / "slice" / "S.full_depth_counts.tsv").write_text(
                "is_id\tn_tail_head_reads\tn_genome_head_reads\nr1\t3\t40\n")
            rerun = dict(RECORD, circle_evidence=dict(RECORD["circle_evidence"], n_genome_head_reads=30))
            (tmp / "S_is_records.json").write_text(json.dumps([rerun, dict(rerun, is_id="new")]))
            n = attach_counts(tmp, tmp / "slice", "S", {"source": "evidence_slice", "cap": 30, "capped": True})
            recs = json.loads((tmp / "S_is_records.json").read_text())
            (tmp / "slice" / "S.full_depth_counts.tsv").write_text("is_id\tn_tail_head_reads\tn_genome_head_reads\nr1\t3\t30\n")
            with self.assertRaises(RuntimeError):
                attach_counts(tmp, tmp / "slice", "S", {"source": "evidence_slice", "cap": 30, "capped": True})
        self.assertEqual(n, 1)
        self.assertEqual(recs[0]["full_depth_counts"], {"n_tail_head_reads": 3, "n_genome_head_reads": 40})
        self.assertEqual(recs[0]["circle_evidence"]["n_genome_head_reads"], 30)
        self.assertEqual(recs[0]["counts_basis"], {"source": "evidence_slice", "cap": 30, "capped": True})
        self.assertIsNone(recs[1]["full_depth_counts"])

    def test_a_second_slice_may_not_change_the_full_depth_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = SliceFixture(Path(tmp))
            (Path(tmp) / "S_is_records_guide.json").write_text(json.dumps([dict(RECORD, insertion_site={
                "contig": "chr1", "pos_5p": 9150, "pos_3p": 9150})]))
            make_slice("S", fx.tmp / "r.fastq.gz", fx.tmp / "g.bam", fx.tmp / "ref.fa", fx.tmp / "s.vcf", None,
                       fx.tmp / "circle" / "S", None, fx.tmp / "out", None, False, fx.tmp / "S_is_records_guide.json")
            table = (Path(tmp) / "out" / "S.full_depth_counts.tsv").read_text()
            (Path(tmp) / "S_is_records_guide.json").write_text(json.dumps([RECORD]))
            with self.assertRaises(RuntimeError):
                make_slice("S", fx.tmp / "r.fastq.gz", fx.tmp / "g.bam", fx.tmp / "ref.fa", fx.tmp / "s.vcf", None,
                           fx.tmp / "circle" / "S", None, fx.tmp / "out", None, False, fx.tmp / "S_is_records_guide.json")
        self.assertIn("r1\t3\t1\t2\t40\t38\t0\t1\t0\n", table)  # w2 covers chr1:9150, nothing spans +-100


class TestFailedSampleRetention(unittest.TestCase):
    def test_first_failures_of_a_step_are_kept_in_full_and_later_ones_lose_their_reads(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            for d in ("fq", "align", "circle", "partial", "slices"):
                (tmp / d).mkdir()
            for s in ("F1", "F2", "D1"):
                (tmp / "fq" / f"{s}.fastq.gz").write_text("x")
                (tmp / "align" / f"{s}.sorted.bam").write_text("x")
            (tmp / "samples.tsv").write_text("srr_accession\nF1\nF2\nD1\n")
            (tmp / "status.tsv").write_text("sample_id\tstatus\tfailed_step\nF1\tfailed\talign\nF2\tfailed\talign\n"
                                            "D1\tdone\t\n")
            result = subprocess.run([sys.executable, str(ROOT / "scripts" / "delete_sample_reads.py"),
                                     "--sample-list", str(tmp / "samples.tsv"), "--slice-dir", str(tmp / "slices"),
                                     "--fastq-dir", str(tmp / "fq"), "--align-dir", str(tmp / "align"),
                                     "--circle-dir", str(tmp / "circle"), "--partial-dir", str(tmp / "partial"),
                                     "--status", str(tmp / "status.tsv"), "--keep-failed-dir", str(tmp / "keep"),
                                     "--keep-failed-n", "1"], capture_output=True, text=True)
            kept = sorted(p.name for p in (tmp / "keep" / "align" / "F1").iterdir())
            f2_gone = not (tmp / "fq" / "F2.fastq.gz").exists() and not (tmp / "keep" / "align" / "F2").exists()
            d1_kept = (tmp / "fq" / "D1.fastq.gz").exists()  # done but no checked slice
        self.assertEqual(kept, ["F1.fastq.gz", "F1.sorted.bam"])
        self.assertTrue(f2_gone)
        self.assertTrue(d1_kept)
        self.assertEqual(result.returncode, 1)


class TestNoAlignedSample(unittest.TestCase):
    def test_a_list_whose_downloads_all_failed_lists_every_sample_as_failed_without_a_traceback(self):
        # tier 1a t1a_0131: no run downloaded, so the align step wrote no alignment_status.tsv
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            for d in ("fq", "align", "sniffles", "circle", "partial", "fmt"):
                (tmp / d).mkdir()
            (tmp / "samples.tsv").write_text("srr_accession\nE1\nE2\n")
            result = subprocess.run([sys.executable, str(ROOT / "scripts" / "run_evidence_slice.py"),
                                     "--sample-list", str(tmp / "samples.tsv"), "--fastq-dir", str(tmp / "fq"),
                                     "--align-dir", str(tmp / "align"), "--sniffles-dir", str(tmp / "sniffles"),
                                     "--circle-dir", str(tmp / "circle"), "--partial-dir", str(tmp / "partial"),
                                     "--formatter-dir", str(tmp / "fmt"), "--out-dir", str(tmp / "slices")],
                                    capture_output=True, text=True)
            with open(tmp / "slices" / "slice_failed.tsv") as handle:
                failed = list(csv.DictReader(handle, delimiter="\t"))
        self.assertNotIn("Traceback", result.stderr)
        self.assertEqual(result.returncode, 1)
        self.assertEqual([(r["sample_id"], r["reason"]) for r in failed], [("E1", "inputs missing"), ("E2", "inputs missing")])


if __name__ == "__main__":
    unittest.main()
