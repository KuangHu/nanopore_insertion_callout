"""Sniffles' time limit grows with the BAM; a run that hits it fails the sample and leaves no VCF, partial or not."""

import os
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from cycle.preprocess import sniffles_runner
from cycle.preprocess.sniffles_runner import SnifflesRunner


def run(bam_bytes, finish):
    """run_sample on a sparse BAM of ``bam_bytes``; Sniffles is replaced by a stand-in that writes part of the
    pending VCF, then either times out or exits 0. Returns (result, timeout given, files left in the sample folder)."""
    seen = {}

    def sniffles(cmd, **kwargs):
        seen["timeout"] = kwargs["timeout"]
        Path(cmd[cmd.index("--vcf") + 1]).write_text("##fileformat=VCFv4.2\n")
        if not finish:
            raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])
        return subprocess.CompletedProcess(cmd, 0, "", "")

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        bam = root / "S.sorted.bam"
        with open(bam, "wb") as handle:
            handle.truncate(bam_bytes)
        with mock.patch.object(sniffles_runner.shutil, "which", return_value="/bin/sniffles"), \
                mock.patch.object(sniffles_runner.subprocess, "run", side_effect=sniffles), \
                mock.patch.object(SnifflesRunner, "_split_read_insertions", return_value=[]):
            runner = SnifflesRunner(output_dir=str(root / "sniffles"), alignment_dir=str(root))
            result = runner.run_sample(bam, root / "ref.fna", "S")
        left = sorted(os.listdir(root / "sniffles" / "S"))
    return result, seen["timeout"], left


class TestSnifflesTimeout(unittest.TestCase):
    def test_limit_grows_with_the_bam(self):
        self.assertEqual(run(10 ** 6, finish=True)[1], 600)
        self.assertEqual(run(19 * 10 ** 9, finish=True)[1], 19 * 300)

    def test_timeout_fails_the_sample_without_a_vcf(self):
        result, timeout, left = run(19 * 10 ** 9, finish=False)
        self.assertIsNone(result)
        self.assertEqual(timeout, 19 * 300)
        self.assertEqual(left, [])

    def test_finished_run_keeps_its_vcf(self):
        result, _, left = run(10 ** 6, finish=True)
        self.assertIsNotNone(result)
        self.assertIn("S.vcf", left)


if __name__ == "__main__":
    unittest.main()
