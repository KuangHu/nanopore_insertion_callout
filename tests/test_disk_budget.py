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
            self.assertEqual(self.run_cmd("release", "--ledger", ledger, "--chunk", "a", "--kept-bytes", "10").returncode, 0)
            self.assertEqual(waiting.wait(timeout=10), 0)  # 10 kept + 50 fits
            never = self.run_cmd("reserve", "--ledger", ledger, "--chunk", "c", "--bytes", "95", "--budget", "100")
            report = self.run_cmd("report", "--ledger", ledger, "--budget", "100")
        self.assertEqual(never.returncode, 2)  # 10 kept by a: 95 can never fit
        self.assertIn("reserved 0.0 GB by 1 running chunks", report.stdout)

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
