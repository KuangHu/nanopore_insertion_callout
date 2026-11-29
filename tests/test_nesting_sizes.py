"""An element inserted into another gives one nesting call at every insertion size from 100 bp to 5 kb
(real minimap2). Between about 500 bp and 1 kb, minimap2 (asm10) reports only one side of the core's
alignment to the host; the part it leaves out is aligned on its own and merged into the call."""

import json
import random
import shutil
import tempfile
import unittest
from pathlib import Path

from cycle.nesting_detector.detector import NestingDetector

SIZES = (100, 300, 500, 700, 900, 1500, 3000, 5000)


def calls(size, seed):
    rng = random.Random(seed)
    rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    element = rnd(1400)
    cut = rng.randint(250, 1150)
    host = element[:cut] + rnd(size) + element[cut - 5:]  # 5 bp target-site duplication
    core = "".join(rng.choice("ACGT".replace(c, "")) if rng.random() < 0.01 else c for c in element)
    records = [{"is_id": name, "sample_id": name, "is_element": {"sequence": seq},
                "flanking_upstream": {"sequence": rnd(80)}, "flanking_downstream": {"sequence": rnd(80)}}
               for name, seq in (("host", host), ("core", core))]
    with tempfile.TemporaryDirectory() as d:
        Path(d, "records.json").write_text(json.dumps(records))
        NestingDetector(output_dir=str(Path(d, "out")), threads=2).run(Path(d, "records.json"), skip_existing=False)
        events = json.loads(Path(d, "out", "nesting_events.json").read_text())
    return [(e["host_is_id"], e["core_is_id"], [i["insertion_size"] for i in e["insertions"]]) for e in events]


@unittest.skipUnless(shutil.which("minimap2"), "minimap2 not installed")
class TestNestingSizes(unittest.TestCase):
    def test_one_call_of_the_right_size_from_100_bp_to_5_kb(self):
        for size in SIZES:
            for seed in (1, 2):
                with self.subTest(size=size, seed=seed):
                    found = calls(size, seed)
                    self.assertEqual(len(found), 1, found)
                    host, core, sizes = found[0]
                    self.assertEqual((host, core, len(sizes)), ("host", "core", 1), found)
                    self.assertAlmostEqual(sizes[0], size + 5, delta=20)


if __name__ == "__main__":
    unittest.main()
