"""Polishing of the fallback read: the raw read is labelled as such when no other read passes the
polishing filter, every record says how many reads polished it, and the reads are aligned with the
sample's own minimap2 preset. minimap2 and racon run for real."""

import random
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cycle.is_formatter.formatter import ISFormatter

RNG = random.Random(20261129)
REAL_RUN = subprocess.run


def rand_seq(n):
    return "".join(RNG.choice("ACGT") for _ in range(n))


@unittest.skipUnless(shutil.which("minimap2") and shutil.which("racon"), "minimap2 and racon are required")
class TestPolishing(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.formatter = ISFormatter(output_dir=str(self.work / "out"), threads=1)
        self.consensus = rand_seq(600)

    def fallback(self, reads, preset="map-ont"):
        fallbacks = []
        result = self.formatter._fallback_flanks_from_longest_read(
            [(name, seq, "I" * len(seq)) for name, seq in reads], self.consensus, self.work, 80, fallbacks, preset)
        return result, fallbacks

    def test_raw_read_when_no_other_read_passes_the_filter(self):
        # Every read holds the element between flanks of its own, so each leaves the backbone
        # inside its flanks and none passes the filter: racon would give the backbone back.
        reads = [(f"copy{i}", rand_seq(650 + 10 * i) + self.consensus + rand_seq(650)) for i in range(4)]
        (element, _, _, method, read_id, n_polishing), fallbacks = self.fallback(reads)
        self.assertEqual((method, read_id, n_polishing), ("longest_read", "copy3", 0))
        self.assertEqual(element, self.consensus)
        self.assertIn("polishing: no read besides the backbone passed the polishing filter; raw read used", fallbacks)

    def test_polished_read_counts_the_reads_that_polished_it(self):
        molecule = rand_seq(700) + rand_seq(80) + self.consensus + rand_seq(80) + rand_seq(700)
        noisy = list(molecule)
        for position in range(720, len(molecule) - 720, 53):
            noisy[position] = "A" if noisy[position] != "A" else "C"
        reads = [("backbone", "".join(noisy))] + [(f"clean{i}", molecule[20 * i:len(molecule) - 20 * i]) for i in range(1, 7)]
        (element, _, _, method, read_id, n_polishing), fallbacks = self.fallback(reads)
        self.assertEqual((method, read_id, n_polishing, element), ("polished_read", "backbone", 6, self.consensus))

    def test_polishing_reads_are_aligned_with_the_sample_preset(self):
        molecule = rand_seq(700) + self.consensus + rand_seq(700)
        reads = [(f"r{i}", molecule[10 * i:len(molecule) - 10 * i]) for i in range(4)]
        commands = []

        def run(cmd, *args, **kwargs):
            commands.append(cmd)
            return REAL_RUN(cmd, *args, **kwargs)

        for preset in ("map-pb", "map-hifi", "map-ont"):
            commands.clear()
            with patch("cycle.is_formatter.formatter.subprocess.run", side_effect=run):
                self.fallback(reads, preset)
            polishing = [c for c in commands if c[0] == "minimap2" and "polish_reads.fq" in str(c[-1])]
            self.assertTrue(polishing)
            self.assertTrue(all(c[c.index("-x") + 1] == preset for c in polishing), polishing)

    def test_batch_gives_each_sample_its_preset(self):
        seen = {}

        def run_sample(circle_dir, sample_id, platform, reference, preset):
            seen[sample_id] = preset

        for sample in ("A", "B", "C"):
            (self.work / sample).mkdir()
        with patch.object(ISFormatter, "run_sample", side_effect=run_sample):
            self.formatter.run_batch({s: self.work / s for s in "ABC"}, parallel=1, presets={"A": "map-pb", "B": "map-hifi"})
        self.assertEqual(seen, {"A": "map-pb", "B": "map-hifi", "C": "map-ont"})


if __name__ == "__main__":
    unittest.main()
