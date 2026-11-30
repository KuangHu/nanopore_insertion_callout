"""The ORF, guide and clustering steps can leave out records whose sequence is one raw read."""

import json
import random
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cycle.guide_finder.finder import GuideFinder
from cycle.is_formatter.config import RAW_READ_METHOD
from cycle.orf_annotator import ORFAnnotator
from cycle.system_clustering.clusterer import SystemClusterer

RNG = random.Random(20261129)
SEQUENCE = "".join(RNG.choice("ACGT") for _ in range(1200))


def records():
    """One polished record and one raw-read record, both with a sequence and an ORF."""
    orf = {"start": 1, "end": 300, "strand": "+", "length_nt": 300, "protein_sequence": "MKV" * 30}
    return [
        {"is_id": f"is-{method}", "sample_id": "S", "assembly_method": method,
         "is_element": {"sequence": SEQUENCE, "length": len(SEQUENCE)},
         "orf_annotation": {"orfs": [orf], "noncoding_regions": []},
         "flanking_upstream": {"sequence": "ACGT"}, "flanking_downstream": {"sequence": "TGCA"}}
        for method in ("polished_read", RAW_READ_METHOD)
    ]


class TestRawReadFilter(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.sample_dir = Path(temp.name) / "formatter" / "S"
        self.sample_dir.mkdir(parents=True)

    def write(self, suffix):
        path = self.sample_dir / f"S_is_records{suffix}.json"
        path.write_text(json.dumps(records()))
        return path

    def test_orf_step_leaves_raw_read_records_unannotated(self):
        if not shutil.which("prodigal"):
            self.skipTest("prodigal is required")
        path = self.write("")
        for skip, raw_annotated in ((False, True), (True, False)):
            out = ORFAnnotator(skip_raw_reads=skip).annotate_sample(path)
            got = {r["assembly_method"]: r["orf_annotation"] is not None for r in json.loads(out.read_text())}
            self.assertEqual(got, {"polished_read": True, RAW_READ_METHOD: raw_annotated})

    def test_guide_step_gives_raw_read_records_no_hits(self):
        path = self.write("_annotated")
        for skip, searched in ((False, ["is-polished_read", f"is-{RAW_READ_METHOD}"]), (True, ["is-polished_read"])):
            with patch.object(GuideFinder, "_search_record", return_value=[]) as search:
                out = GuideFinder(skip_raw_reads=skip).find_guides_sample(path)
            self.assertEqual([call.args[0]["is_id"] for call in search.call_args_list], searched)
            self.assertEqual([r["guide_hits"] for r in json.loads(out.read_text())], [[], []])

    def test_clustering_leaves_out_raw_read_records(self):
        self.write("_guide")
        for skip, kept in ((False, {"is-polished_read", f"is-{RAW_READ_METHOD}"}), (True, {"is-polished_read"})):
            with patch("shutil.which", return_value="fake"):
                clusterer = SystemClusterer(output_dir=self.sample_dir.parent.parent / f"out_{skip}",
                                            skip_raw_reads=skip)
            clusterer.output_dir.mkdir(exist_ok=True)
            fasta, metadata = clusterer.extract_proteins([self.sample_dir.parent])
            self.assertEqual(set(metadata), kept)
            self.assertEqual(fasta.read_text().count(">"), len(kept))


if __name__ == "__main__":
    unittest.main()
