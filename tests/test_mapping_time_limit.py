"""Circle and partial-circle mapping stop at a per-sample time limit: the sample fails at that step with
reason "mapping time", keeps its checked slice, and its reads go as a done sample's."""

import csv
import hashlib
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pandas as pd

from cycle.circle_detect import circle_finder
from cycle.circle_detect.circle_finder import CircleFinder
from cycle.evidence_slice import make_slice
from cycle.partial_circle import detector
from cycle.partial_circle.detector import PartialCircleDetector
from cycle.utils import MAPPING_TIME, mapping_time_limit
from test_evidence_slice import SliceFixture

ROOT = Path(__file__).resolve().parents[1]


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def sparse(path, size):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as handle:
        handle.truncate(size)
    return path


def timed_out(cmd_a, cmd_b, timeout=None):
    raise subprocess.TimeoutExpired(cmd_a, timeout)


class TestLimit(unittest.TestCase):
    def test_ninety_minutes_or_thirty_minutes_per_gb_of_the_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            fq = sparse(Path(tmp) / "S.fastq.gz", 10)
            self.assertEqual(mapping_time_limit(1e9, fq), 5400)
            self.assertEqual(mapping_time_limit("2385125419.0", fq), 5400)
            self.assertEqual(mapping_time_limit(4e9, fq), 7200)
            self.assertEqual(mapping_time_limit("6000000000.0", fq), 10800)

    def test_without_total_bases_the_fastq_size_stands_in(self):
        with tempfile.TemporaryDirectory() as tmp:
            fq = sparse(Path(tmp) / "S.fastq.gz", 5 * 10 ** 9)
            for missing in (None, "", float("nan"), "0"):
                self.assertEqual(mapping_time_limit(missing, fq), 9000, missing)


class TestCircleStep(unittest.TestCase):
    def finder(self, out):
        with mock.patch.object(circle_finder.shutil, "which", return_value="/bin/tool"):
            return CircleFinder(output_dir=str(out))

    def test_mapping_stopped_at_the_limit_leaves_no_bam_and_its_reason(self):
        with tempfile.TemporaryDirectory() as tmp:
            sample = Path(tmp) / "circle" / "S"
            sample.mkdir(parents=True)
            with mock.patch.object(circle_finder, "run_checked_pipe", side_effect=timed_out):
                bam = self.finder(Path(tmp) / "circle")._map_reads(Path(tmp) / "S.fastq.gz", sample / "bait.fa",
                                                                   sample / "S.circle.sorted.bam", timeout=5400)
            left = sorted(p.name for p in sample.iterdir())
            reason = (sample / MAPPING_TIME).read_text().strip()
        self.assertIsNone(bam)
        self.assertEqual(left, [MAPPING_TIME])
        self.assertEqual(reason, "mapping time: circle mapping stopped at its limit of 5400 s")

    def test_a_mapping_that_finishes_removes_an_earlier_reason(self):
        def finished(cmd_a, cmd_b, timeout=None):
            Path(cmd_b[cmd_b.index("-o") + 1]).write_text("bam")

        def index(cmd, **kwargs):
            Path(cmd[-1] + ".bai").write_text("bai")
            return subprocess.CompletedProcess(cmd, 0, "", "")

        with tempfile.TemporaryDirectory() as tmp:
            sample = Path(tmp) / "circle" / "S"
            write(sample / MAPPING_TIME, "mapping time: earlier\n")
            with mock.patch.object(circle_finder, "run_checked_pipe", side_effect=finished), \
                    mock.patch.object(circle_finder.subprocess, "run", side_effect=index):
                bam = self.finder(Path(tmp) / "circle")._map_reads(Path(tmp) / "S.fastq.gz", sample / "bait.fa",
                                                                   sample / "S.circle.sorted.bam", timeout=5400)
            left = sorted(p.name for p in sample.iterdir())
        self.assertEqual(bam, sample / "S.circle.sorted.bam")
        self.assertEqual(left, ["S.circle.sorted.bam", "S.circle.sorted.bam.bai"])

    def test_each_sample_gets_the_limit_for_its_bases(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            sparse(tmp / "fq" / "A.fastq.gz", 10)
            sparse(tmp / "fq" / "B.fastq.gz", 10)
            metadata = pd.DataFrame({"srr_accession": ["A", "B"], "platform": ["OXFORD_NANOPORE"] * 2,
                                     "total_bases": [4e9, 1e9]})
            finder = self.finder(tmp / "circle")
            with mock.patch.object(CircleFinder, "run_sample", return_value=None) as run_sample:
                finder.run_batch({"A": tmp / "A.table.txt", "B": tmp / "B.table.txt"}, metadata, tmp / "fq")
            limits = {c.kwargs["sample_id"]: c.kwargs["map_timeout"] for c in run_sample.call_args_list}
        self.assertEqual(limits, {"A": 7200, "B": 5400})


class TestPartialCircleStep(unittest.TestCase):
    def test_mapping_stopped_at_the_limit_leaves_no_bam_and_its_reason(self):
        with tempfile.TemporaryDirectory() as tmp:
            sample = Path(tmp) / "partial" / "S"
            sample.mkdir(parents=True)
            with mock.patch.object(detector.shutil, "which", return_value="/bin/tool"), \
                    mock.patch.object(detector, "run_checked_pipe", side_effect=timed_out):
                bam = PartialCircleDetector(output_dir=str(Path(tmp) / "partial"))._map_reads(
                    Path(tmp) / "S.fastq.gz", sample / "S_is_ref.fa", sample / "S.partial.nsorted.bam", timeout=7200)
            left = sorted(p.name for p in sample.iterdir())
            reason = (sample / MAPPING_TIME).read_text().strip()
        self.assertIsNone(bam)
        self.assertEqual(left, [MAPPING_TIME])
        self.assertEqual(reason, "mapping time: partial-circle mapping stopped at its limit of 7200 s")

    def test_the_batch_gives_each_sample_its_limit(self):
        spec = importlib.util.spec_from_file_location("run_partial_circle_batch", ROOT / "scripts" / "run_partial_circle_batch.py")
        batch = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(batch)
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            for s in ("A", "B"):
                write(tmp / "fmt" / s / f"{s}_is_records_guide.json", "[]")
                sparse(tmp / "fq" / f"{s}.fastq.gz", 10)
            write(tmp / "samples.tsv", "srr_accession\tplatform\ttotal_bases\nA\tOXFORD_NANOPORE\t4000000000.0\n"
                                       "B\tOXFORD_NANOPORE\t\n")
            with mock.patch.object(batch.subprocess, "run") as run:
                failures = batch.run_batch(tmp / "fmt", tmp / "fq", tmp / "out", sample_list=tmp / "samples.tsv")
            limits = {c.args[0][c.args[0].index("--sample-id") + 1]: c.args[0][c.args[0].index("--map-timeout") + 1]
                      for c in run.call_args_list}
        self.assertEqual(failures, [])
        self.assertEqual(limits, {"A": "7200", "B": "5400"})


class TestGate(unittest.TestCase):
    def test_a_stopped_mapping_fails_the_sample_at_its_step_with_the_reason_and_no_memory_retry(self):
        with tempfile.TemporaryDirectory() as tmp:
            c = Path(tmp)
            write(c / "samples.tsv", "srr_accession\nC\nP\n")
            write(c / "alignments/alignment_status.tsv", "sample_id\tstatus\tmapping_rate\nC\tok\t0.9\nP\tok\t0.9\n")
            for s in ("C", "P"):
                write(c / f"alignments/{s}.sorted.bam", "x")
                write(c / f"sniffles_output/{s}/{s}.table.txt", "UUID\n")
                write(c / f"evidence_slices/{s}/SLICE_OK", "md5\n")
            write(c / "circle_output/C/C_bait.fa", ">u1\nACGT\n")
            write(c / "circle_output/C/MAPPING_TIME", "mapping time: circle mapping stopped at its limit of 5400 s\n")
            write(c / "circle_output/P/P_circle_summary.tsv", "is_uuid\nu1\n")
            fmt = c / "is_formatter_output/P"
            write(fmt / "P_is_records.json", json.dumps([{"is_id": "u1"}]))
            write(fmt / "P_is_records_annotated.json", json.dumps([{"is_id": "u1", "boundary_convention": "as_called"}]))
            write(fmt / "P_is_records_guide.json", "[]")
            write(c / "partial_circle_output/P/MAPPING_TIME", "mapping time: partial-circle mapping stopped at its limit of 7200 s\n")
            # a kill line naming the sample must not make a mapping-time failure a memory retry
            write(c / "chunk.log", "C: minimap2 Killed\nP: samtools sort died with <Signals.SIGKILL: 9>\n")
            result = subprocess.run([sys.executable, str(ROOT / "scripts/chunk_status.py"), "--sample-list", str(c / "samples.tsv"),
                                     "--chunk-dir", str(c), "--log", str(c / "chunk.log")], capture_output=True, text=True)
            table = {r["sample_id"]: r for r in csv.DictReader(open(c / "sample_status.tsv"), delimiter="\t")}
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual([table["C"][k] for k in ("status", "failed_step", "reason", "memory")],
                         ["failed", "circle", "mapping time: circle mapping stopped at its limit of 5400 s", "no"])
        self.assertEqual([table["P"][k] for k in ("status", "failed_step", "reason", "memory")],
                         ["failed", "partial", "mapping time: partial-circle mapping stopped at its limit of 7200 s", "no"])


class TestSliceAndDeletion(unittest.TestCase):
    def test_a_sample_without_circle_output_still_gets_its_slice(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = SliceFixture(Path(tmp))
            stopped = Path(tmp) / "stopped" / "S"
            write(stopped / "S_bait.fa", ">u1\nACGT\n")
            write(stopped / MAPPING_TIME, "mapping time: circle mapping stopped at its limit of 5400 s\n")
            t = fx.tmp
            info = make_slice("S", t / "r.fastq.gz", t / "g.bam", t / "ref.fa", t / "s.vcf", None, stopped, None, t / "out")
            cram = (t / "out" / "S.evidence.cram").exists()
        self.assertTrue(cram)
        self.assertGreater(info["n_records_kept"], 0)

    def test_reads_of_a_mapping_time_failure_go_as_a_done_samples_and_never_to_keep_failed(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            fx = SliceFixture(tmp)
            for d in ("fq", "align", "partial"):
                (tmp / d).mkdir()
            for s in ("S", "M"):
                (tmp / "fq" / f"{s}.fastq.gz").write_text("x")
                (tmp / "align" / f"{s}.sorted.bam").write_text("x")
            slices = tmp / "slices"
            fx.run(out="slices/S")
            (slices / "S" / "SLICE_OK").write_text(hashlib.md5((slices / "S" / "S.evidence.cram").read_bytes()).hexdigest())
            (tmp / "samples.tsv").write_text("srr_accession\nS\nM\n")
            reason = "mapping time: circle mapping stopped at its limit of 5400 s"
            (tmp / "status.tsv").write_text(f"sample_id\tstatus\tfailed_step\treason\nS\tfailed\tcircle\t{reason}\n"
                                            f"M\tfailed\tcircle\t{reason}\n")
            result = subprocess.run([sys.executable, str(ROOT / "scripts" / "delete_sample_reads.py"),
                                     "--sample-list", str(tmp / "samples.tsv"), "--slice-dir", str(slices),
                                     "--fastq-dir", str(tmp / "fq"), "--align-dir", str(tmp / "align"),
                                     "--circle-dir", str(tmp / "circle"), "--partial-dir", str(tmp / "partial"),
                                     "--status", str(tmp / "status.tsv"), "--keep-failed-dir", str(tmp / "keep"),
                                     "--keep-failed-n", "5"], capture_output=True, text=True)
            s_gone = [not (tmp / p).exists() for p in ("fq/S.fastq.gz", "align/S.sorted.bam", "circle/S/S.circle.sorted.bam")]
            m_kept = (tmp / "fq" / "M.fastq.gz").exists()  # no checked slice: kept where it is
            keep_failed = (tmp / "keep").exists()
            actions = {(r["sample"], r["action"]) for r in csv.DictReader(open(slices / "deletion_log.tsv"), delimiter="\t")}
        self.assertEqual(s_gone, [True, True, True])
        self.assertTrue(m_kept)
        self.assertFalse(keep_failed)
        self.assertEqual(actions, {("S", "deleted"), ("M", "kept")})
        self.assertEqual(result.returncode, 1)  # M: a slice-less sample is refused, as a done one would be


if __name__ == "__main__":
    unittest.main()
