"""A chunk's disk reservation: bytes per base by platform, and the top-up after the download."""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from test_run_chunk_gate import GATE, STEPS

ROOT = Path(__file__).resolve().parents[1]
BUDGET = [sys.executable, str(ROOT / "scripts" / "disk_budget.py")]
HEADER = "srr_accession\tplatform\tinstrument\ttotal_bases\n"


def run(*args, timeout=20):
    return subprocess.run(BUDGET + list(args), capture_output=True, text=True, timeout=timeout)


def estimate(table, *options):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "samples.tsv"
        path.write_text(table)
        result = run("estimate", "--samples", str(path), *options)
    assert result.returncode == 0, result.stderr
    return int(result.stdout)


class TestEstimate(unittest.TestCase):
    def test_bytes_per_base_follow_the_platform(self):
        table = HEADER + ("A\tOXFORD_NANOPORE\tMinION\t1e9\n"
                          "B\tPACBIO_SMRT\tPacBio RS II\t1e9\n"
                          "C\tPACBIO_SMRT\tSequel\t1e9\n"
                          "D\tPACBIO_SMRT\tSequel IIe\t1e9\n"
                          "E\tPACBIO_SMRT\tRevio\t1e9\n")
        self.assertEqual(estimate(table), 2_000_000_000 + 4_600_000_000 + 3_100_000_000 + 3 * 3_600_000_000)

    def test_a_platform_not_listed_takes_the_largest_factor(self):
        self.assertEqual(estimate(HEADER + "A\tILLUMINA\tHiSeq\t1e9\n"), 2_000_000_000 + 4_600_000_000)

    def test_downloaded_bases_win_over_the_metadata(self):
        table = ("srr_accession\tplatform\tinstrument\ttotal_bases\tdownload_status\tfastq_bases\n"
                 "A\tOXFORD_NANOPORE\tMinION\t1e9\tok\t3000000000\n"      # metadata understated
                 "B\tOXFORD_NANOPORE\tMinION\t\tok\t1000000000\n"         # no bases in the metadata
                 "C\tOXFORD_NANOPORE\tMinION\t1e9\tfailed\t\n"            # not downloaded: the metadata's
                 "D\tOXFORD_NANOPORE\tMinION\t\tfailed\t\n")              # nothing known: 0
        self.assertEqual(estimate(table), 2_000_000_000 + round(4.6 * 5e9))

    def test_scale_applies_to_the_per_run_part_only_and_scale_1_changes_nothing(self):
        table = HEADER + ("A\tOXFORD_NANOPORE\tMinION\t1234567891\n"
                          "B\tPACBIO_SMRT\tPacBio RS II\t987654321\n"
                          "C\tPACBIO_SMRT\tSequel II\t\n")
        self.assertEqual(estimate(table, "--scale", "1"), estimate(table))
        self.assertAlmostEqual(estimate(table, "--scale", "0.5"),
                               2_000_000_000 + 0.5 * (4.6 * 1234567891 + 3.1 * 987654321), delta=1)

    def test_estimate_imported_with_samples_only_gives_the_same_bytes(self):
        """A caller that imports disk_budget and passes a Namespace holding only samples (the launch dispatcher)."""
        import importlib.util
        import io
        from argparse import Namespace
        from contextlib import redirect_stdout
        spec = importlib.util.spec_from_file_location("disk_budget", ROOT / "scripts" / "disk_budget.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        table = HEADER + "A\tOXFORD_NANOPORE\tMinION\t1234567891\nB\tPACBIO_SMRT\tPacBio RS II\t987654321\n"
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "samples.tsv"
            path.write_text(table)
            out = io.StringIO()
            with redirect_stdout(out):
                module.estimate(Namespace(samples=str(path)))
        self.assertEqual(int(out.getvalue()), estimate(table))


class TestTopup(unittest.TestCase):
    def test_a_topup_raises_without_waiting_never_lowers_and_holds_new_chunks(self):
        with tempfile.TemporaryDirectory() as tmp:
            ledger = str(Path(tmp) / "ledger")
            for chunk, n in (("a", "50"), ("b", "40")):
                self.assertEqual(run("reserve", "--ledger", ledger, "--chunk", chunk, "--bytes", n, "--budget", "100").returncode, 0)
            raised = run("topup", "--ledger", ledger, "--chunk", "a", "--bytes", "90", "--budget", "100", timeout=10)
            self.assertEqual(raised.returncode, 0, raised.stderr)  # 90 + 40 > 100, and it did not wait
            self.assertIn("reservation raised from", raised.stdout)
            self.assertEqual((Path(ledger) / "reserved" / "a").read_text(), "90")
            lower = run("topup", "--ledger", ledger, "--chunk", "a", "--bytes", "60", "--budget", "100")
            self.assertIn("covers the downloaded reads", lower.stdout)
            self.assertEqual((Path(ledger) / "reserved" / "a").read_text(), "90")
            waiting = subprocess.Popen(BUDGET + ["reserve", "--ledger", ledger, "--chunk", "c", "--bytes", "10",
                                                 "--budget", "100", "--poll", "1"], stdout=subprocess.PIPE, text=True)
            with self.assertRaises(subprocess.TimeoutExpired):
                waiting.wait(timeout=3)  # 90 + 40 + 10 > 100
            self.assertEqual(run("release", "--ledger", ledger, "--chunk", "b", "--kept-bytes", "0").returncode, 0)
            self.assertEqual(waiting.wait(timeout=10), 0)  # 90 + 10 fits


DOWNLOAD = '''import sys
from pathlib import Path
argv = sys.argv
if "download" in argv:
    out = Path(argv[argv.index("--fastq-dir") + 1])
    out.mkdir(parents=True, exist_ok=True)
    (out / "download_status.tsv").write_text(
        "srr_accession\\tplatform\\tinstrument\\ttotal_bases\\tdownload_status\\tfastq_bases\\n"
        "S\\tOXFORD_NANOPORE\\tMinION\\t1000000000\\tok\\t2000000000\\n")
'''


def run_chunk_log(**extra_env):
    """scripts/run_chunk.sh on one 1 Gb nanopore run whose download gives 2 Gb, every step stubbed: (exit, chunk.log)."""
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        scripts = t / "code" / "scripts"
        scripts.mkdir(parents=True)
        for name in ("run_chunk.sh", "disk_budget.py"):
            shutil.copy(ROOT / "scripts" / name, scripts)
        for name in STEPS:
            if name != "disk_budget.py":
                (scripts / name).write_text("")
        (scripts / "run_pipeline.py").write_text(DOWNLOAD)
        (scripts / "chunk_status.py").write_text(GATE)
        (t / "bin").mkdir()
        (t / "bin" / "squeue").write_text("#!/bin/sh\nexit 1\n")
        (t / "bin" / "squeue").chmod(0o755)
        (t / "bin" / "python").symlink_to(sys.executable)
        (t / "samples.tsv").write_text(HEADER + "S\tOXFORD_NANOPORE\tMinION\t1000000000\n")
        chunk = t / "chunk"
        chunk.mkdir()
        (chunk / "gate_plan.txt").write_text("0 no\n")
        env = dict(os.environ, PATH=f"{t / 'bin'}:{os.environ['PATH']}", CYCLE_CLUSTER="test", ISFINDER_FASTA="x",
                   TNP_HMM="x", KEEP_FAILED_DIR=str(t / "keep_failed"), DISK_LEDGER=str(t / "ledger"),
                   DISK_BUDGET="1e12", TMPDIR=str(t), LOCAL_MIN_FREE_GB="0", DISK_SAMPLE_SEC="1", **extra_env)
        result = subprocess.run(["bash", str(scripts / "run_chunk.sh"), str(t / "samples.tsv"), str(chunk)],
                                env=env, capture_output=True, text=True, timeout=120)
        return result.returncode, (chunk / "chunk.log").read_text()


class TestRunChunkReservation(unittest.TestCase):
    def test_run_chunk_reserves_by_platform_and_tops_up_after_the_download(self):
        code, log = run_chunk_log()
        self.assertEqual(code, 0, log)
        self.assertIn("chunk: reserved 7 GB", log)  # 2 GB + 4.6 x 1 Gb
        self.assertIn("chunk: reservation raised from 7 to 11 GB after the download", log)  # 2 GB + 4.6 x 2 Gb
        self.assertIn("CHUNK_GATE_EXIT=0", log)

    def test_disk_reserve_scale_scales_the_reservation_and_the_topup(self):
        code, log = run_chunk_log(DISK_RESERVE_SCALE="0.5")
        self.assertEqual(code, 0, log)
        self.assertIn("chunk: reserved 4 GB", log)  # 2 GB + 0.5 x 4.6 x 1 Gb
        self.assertIn("chunk: reservation raised from 4 to 7 GB after the download", log)  # 2 GB + 0.5 x 4.6 x 2 Gb
        self.assertIn("CHUNK_GATE_EXIT=0", log)


if __name__ == "__main__":
    unittest.main()
