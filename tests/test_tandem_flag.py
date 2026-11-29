"""Records beside their own copy in the reference: junction reads of a tandem look like circle reads."""

import random
import tempfile
import unittest
from pathlib import Path

from cycle.is_formatter import ISFormatter

RNG = random.Random(5)


def seq(n):
    return "".join(RNG.choice("ACGT") for _ in range(n))


UNIT = seq(1000)
REFERENCE = seq(10000) + UNIT + seq(19000)  # one copy of UNIT at 10000-11000
OTHER = seq(1000)                           # in no reference


def record(name, sequence, start, group=None):
    return {"is_id": name, "element_group": group or name, "circle_evidence": {},
            "is_element": {"sequence": sequence, "contig": "chr1", "start": start}}


class TestTandemFlag(unittest.TestCase):
    def flag(self, records, with_reference=True):
        with tempfile.TemporaryDirectory() as tmp:
            reference = Path(tmp) / "ref.fa"
            reference.write_text(f">chr1\n{REFERENCE}\n")
            formatter = ISFormatter(output_dir=tmp, threads=1)
            formatter._flag_tandem(records, reference if with_reference else None, Path(tmp))
        return {r["is_id"]: r["circle_evidence"] for r in records}

    def test_copy_beside_the_site_is_flagged(self):
        flags = self.flag([record("dup", UNIT, 11000), record("new", OTHER, 11000)])
        self.assertIs(flags["dup"]["tandem_confounded"], True)
        self.assertGreaterEqual(flags["dup"]["local_copy_fraction"], 0.9)
        self.assertIs(flags["new"]["tandem_confounded"], False)
        self.assertEqual(flags["new"]["local_copy_fraction"], 0.0)

    def test_copy_far_from_the_site_is_not_flagged(self):
        flags = self.flag([record("far", UNIT, 29500 + 20000)])
        self.assertIs(flags["far"]["tandem_confounded"], False)

    def test_copy_a_few_kb_away_is_another_insertion(self):
        flags = self.flag([record("near", UNIT, 16000)])
        self.assertIs(flags["near"]["tandem_confounded"], False)

    def test_copies_sharing_counts_are_all_flagged(self):
        flags = self.flag([record("dup", UNIT, 11000, "g"), record("copy", UNIT[:900] + OTHER[:100], 60000, "g")])
        self.assertIs(flags["copy"]["tandem_confounded"], True)

    def test_no_reference_leaves_the_flag_unset(self):
        flags = self.flag([record("dup", UNIT, 11000)], with_reference=False)
        self.assertIsNone(flags["dup"]["tandem_confounded"])



INNER = seq(600)                            # a part of the element with many copies in the genome
SPACER = [seq(1400) for _ in range(150)]
MANY = "".join(s + INNER for s in SPACER)   # 150 copies of INNER, one every 2 kb


class TestRecordIdsDoNotChangeResults(unittest.TestCase):
    """minimap2 breaks ties by the query name, and record IDs are random."""

    def test_local_copy_of_a_many_copy_part_is_found_whatever_the_id(self):
        element = seq(1000) + INNER + seq(400)
        site = 75 * 2000                    # right after the 75th copy of INNER
        fractions = set()
        with tempfile.TemporaryDirectory() as tmp:
            reference = Path(tmp) / "ref.fa"
            reference.write_text(f">chr1\n{MANY}\n")
            formatter = ISFormatter(output_dir=tmp, threads=1)
            for name in ("a", "b", "c", "d", "e", "f"):
                records = [record(name, element, site)]
                formatter._flag_tandem(records, reference, Path(tmp))
                fractions.add(records[0]["circle_evidence"]["local_copy_fraction"])
        self.assertEqual(len(fractions), 1, fractions)
        self.assertAlmostEqual(fractions.pop(), 0.3, delta=0.02)

    def test_copies_are_grouped_the_same_whatever_the_ids(self):
        element, other = seq(800), seq(800)

        def grouped(names):
            records = []
            for i, name in enumerate(names):
                records.append({
                    "is_id": name, "element_group": name, "n_copies": 1, "evidence": "none",
                    "is_element": {"sequence": other if i == 0 else element, "contig": "chr1",
                                   "start": 5000 * i, "end": 5000 * i},
                    "circle_evidence": {"n_tail_head_reads": i % 3, "n_tail_head_clipped_reads": 0,
                                        "n_multipass_circle_reads": 0, "n_genome_head_reads": 1,
                                        "n_tail_genome_reads": 1, "tail_head_read_ids": [],
                                        "multipass_read_ids": [], "example_th_read_id": f"read{i}"}})
            with tempfile.TemporaryDirectory() as tmp:
                ISFormatter(output_dir=tmp, threads=1)._group_copies(records, Path(tmp), 0.93)
            return [(r["n_copies"], r["circle_evidence"]["n_tail_head_reads"],
                     r["circle_evidence"]["example_th_read_id"]) for r in records]

        first = grouped([f"id{i:03d}" for i in range(61)])
        self.assertEqual(first[0][0], 1)
        self.assertEqual({row[0] for row in first[1:]}, {60})
        self.assertEqual(first, grouped([f"x{(7919 * i) % 1000:03d}" for i in range(61)]))


if __name__ == "__main__":
    unittest.main()
