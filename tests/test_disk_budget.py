"""The run-wide disk ledger: chunks reserve before downloading and wait when the budget is full."""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from cycle.utils import sort_temp

ROOT = Path(__file__).resolve().parents[1]
BUDGET = [sys.executable, str(ROOT / "scripts" / "disk_budget.py")]


class TestDiskBudget(unittest.TestCase):
    def run_cmd(self, *args, timeout=20):
        return subprocess.run(BUDGET + list(args), capture_output=True, text=True, timeout=timeout)

    def test_reserve_wait_release(self):
        with tempfile.TemporaryDirectory() as tmp:
            ledger = str(Path(tmp) / "ledger")
            first = self.run_cmd("reserve", "--ledger", ledger, "--chunk", "a", "--bytes", "60", "--budget", "100")
            self.assertEqual(first.returncode, 0, first.stderr)
            waiting = subprocess.Popen(BUDGET + ["reserve", "--ledger", ledger, "--chunk", "b", "--bytes", "50",
                                                 "--budget", "100", "--poll", "1"], stdout=subprocess.PIPE, text=True)
            with self.assertRaises(subprocess.TimeoutExpired):
                waiting.wait(timeout=3)  # 60 + 50 > 100: b waits
            self.assertEqual(self.run_cmd("release", "--ledger", ledger, "--chunk", "a", "--kept-bytes", "80").returncode, 0)
            self.assertEqual(waiting.wait(timeout=10), 0)  # kept data does not count against the transient budget
            too_big = self.run_cmd("reserve", "--ledger", ledger, "--chunk", "c", "--bytes", "101", "--budget", "100")
            report = self.run_cmd("report", "--ledger", ledger, "--budget", "100")
        self.assertEqual(too_big.returncode, 2)
        self.assertIn("reserved 0.0 GB by 1 running chunks", report.stdout)

    def test_report_peak_starts_from_an_empty_sample(self):
        with tempfile.TemporaryDirectory() as tmp:
            chunk = Path(tmp) / "chunks" / "a"
            chunk.mkdir(parents=True)
            (chunk / "disk_usage.tsv").write_text(
                "epoch\tdownloads\tbams\tcache\tslices\toutputs\tlocal_tmp\n"
                "1200\t0\t0\t0\t0\t0\t0\n"           # a chunk's first sample: nothing on disk yet
                "1800\t2000000000\t1000000000\t0\t0\t5\t7\n")
            report = self.run_cmd("report", "--ledger", str(Path(tmp) / "ledger"), "--budget", "10000000000",
                                  "--chunks-root", str(Path(tmp) / "chunks"))
        self.assertEqual(report.returncode, 0, report.stderr)
        self.assertIn("peak transient scratch use (downloads, BAMs, cache) 3.0 GB", report.stdout)

    def test_kept_cap_holds_new_chunks_until_finished_ones_move(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            ledger, root, dest = str(tmp / "ledger"), tmp / "chunks", tmp / "long_term"
            (root / "a" / "slices").mkdir(parents=True)
            (root / "a" / "slices" / "S.cram").write_bytes(b"x" * 1000)
            self.run_cmd("reserve", "--ledger", ledger, "--chunk", "a", "--bytes", "10", "--budget", "100")
            self.run_cmd("release", "--ledger", ledger, "--chunk", "a", "--kept-bytes", "1000")
            waiting = subprocess.Popen(BUDGET + ["reserve", "--ledger", ledger, "--chunk", "b", "--bytes", "10", "--budget", "100",
                                                 "--kept-cap", "500", "--poll", "1"], stdout=subprocess.PIPE, text=True)
            with self.assertRaises(subprocess.TimeoutExpired):
                waiting.wait(timeout=3)  # 1000 kept >= 500 cap
            moved = self.run_cmd("move", "--ledger", ledger, "--chunks-root", str(root), "--dest", str(dest))
            self.assertEqual(moved.returncode, 0, moved.stderr)
            self.assertEqual(waiting.wait(timeout=10), 0)
            self.assertEqual((dest / "a" / "slices" / "S.cram").read_bytes(), b"x" * 1000)
            self.assertFalse((root / "a").exists())

    def test_sort_spills_go_to_the_job_folder_when_set(self):
        import os
        old = os.environ.pop("CYCLE_TMP", None)
        try:
            self.assertEqual(sort_temp("S"), [])
            os.environ["CYCLE_TMP"] = "/local/job"
            self.assertEqual(sort_temp("S"), ["-T", "/local/job/S.sort"])
        finally:
            os.environ.pop("CYCLE_TMP", None)
            if old is not None:
                os.environ["CYCLE_TMP"] = old


if __name__ == "__main__":
    unittest.main()
