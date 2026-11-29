"""Nesting events do not depend on record names, and every copy of an element is paired (real minimap2).

Each host is one element with a 1500 bp element inserted 700 bp into it (and a 5 bp target-site
duplication); each core is the same element without the insertion. Hosts and cores sit between
different flanks. minimap2's default limit of 5 secondary hits would leave out pairs here, as each
core has 8 hosts.
"""

import json
import random
import shutil
import tempfile
import unittest
from pathlib import Path

from cycle.nesting_detector.detector import NestingDetector

N_HOSTS, N_CORES = 8, 3


def records(names):
    rng = random.Random(5)
    rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    element, inserted = rnd(1400), rnd(1500)
    host_element = element[:700] + inserted + element[695:]
    out = []
    for i, name in enumerate(names):
        host = i < N_HOSTS
        out.append({
            "is_id": name, "sample_id": f"H{i}" if host else f"C{i - N_HOSTS}",
            "is_element": {"sequence": host_element if host else element},
            "flanking_upstream": {"sequence": rnd(80)}, "flanking_downstream": {"sequence": rnd(80)},
        })
    return out


def events(names):
    with tempfile.TemporaryDirectory() as d:
        Path(d, "records.json").write_text(json.dumps(records(names)))
        NestingDetector(output_dir=str(Path(d, "out")), threads=2).run(Path(d, "records.json"), skip_existing=False)
        found = json.loads(Path(d, "out", "nesting_events.json").read_text())
    # events keyed by samples, the record IDs left out
    return {(e["host_sample_id"], e["core_sample_id"]): {k: v for k, v in e.items() if not k.endswith("_is_id")}
            for e in found}


@unittest.skipUnless(shutil.which("minimap2"), "minimap2 not installed")
class TestNestingNames(unittest.TestCase):
    def test_every_host_is_paired_with_every_core(self):
        found = events([f"id{i:02d}" for i in range(N_HOSTS + N_CORES)])
        self.assertEqual(set(found), {(f"H{h}", f"C{c}") for h in range(N_HOSTS) for c in range(N_CORES)})
        for event in found.values():
            self.assertEqual(len(event["insertions"]), 1)
            self.assertAlmostEqual(event["insertions"][0]["insertion_size"], 1505, delta=10)

    def test_record_names_do_not_change_the_events(self):
        n = N_HOSTS + N_CORES
        ascending = events([f"id{i:02d}" for i in range(n)])  # hosts sort before cores
        descending = events([f"id{n - i:02d}" for i in range(n)])  # cores sort before hosts
        self.assertEqual(ascending, descending)


if __name__ == "__main__":
    unittest.main()
