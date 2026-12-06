"""The sample's taxid resolves a reference only when the organism name and its genus both fail."""

import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from cycle.preprocess.reference_genome import ReferenceGenomeResolver

TAXONOMY_JSON = (
    '{"query":["2796450"],"taxonomy":{"classification":{"genus":{"id":1386,"name":"Bacillus"},'
    '"species":{"id":2796450,"name":"Bacillus sp. TH87"}},"rank":"SPECIES","tax_id":2796450}}\n'
)


class TestTaxidFallback(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        fai = Path(self.tmp.name) / "g.fna.fai"
        fai.write_text("chr\t5000000\t0\t80\t81\n")
        with patch("shutil.which", return_value="/fake"):
            self.r = ReferenceGenomeResolver(output_dir=self.tmp.name)
        self.download = lambda acc: {"accession": acc, "fasta": Path(self.tmp.name) / "g.fna", "fai": fai}

    def tearDown(self):
        self.tmp.cleanup()

    def resolve(self, organism, taxid, answers, genus_taxid=None):
        """resolve_one with NCBI answers by query; returns (accession or None, queries made, genus lookups)."""
        queries = []

        def query(taxon, reference=True):
            queries.append(taxon)
            return answers.get(taxon)

        with patch.object(self.r, "_query_taxon", side_effect=query), \
             patch.object(ReferenceGenomeResolver, "_length", return_value=5_000_000), \
             patch.object(ReferenceGenomeResolver, "_genus_taxid", return_value=genus_taxid) as genus, \
             patch.object(self.r, "_download", side_effect=self.download):
            info = self.r.resolve_one(organism, taxid)
        return (info["accession"] if info else None), queries, genus.call_count

    def test_bracketed_genus_resolves_by_taxid(self):
        acc, queries, _ = self.resolve("[Ruminococcus] torques", 33039, {"33039": "GCF_014287355.1"})
        self.assertEqual(acc, "GCF_014287355.1")
        self.assertEqual(queries, ["[Ruminococcus] torques", "[Ruminococcus]", "33039"])

    def test_taxid_without_genome_falls_back_to_its_genus(self):
        acc, queries, genus = self.resolve("Bacillus sp. TH87", 2796450, {"1386": "GCF_000009045.1"}, genus_taxid=1386)
        self.assertEqual(acc, "GCF_000009045.1")
        self.assertEqual(queries, ["Bacillus sp. TH87", "Bacillus", "2796450", "1386"])
        self.assertEqual(genus, 1)

    def test_name_that_resolves_never_uses_the_taxid(self):
        acc, queries, genus = self.resolve("Escherichia coli", 562, {"Escherichia coli": "GCF_000005845.2", "562": "GCF_OTHER"})
        self.assertEqual(acc, "GCF_000005845.2")
        self.assertEqual(queries, ["Escherichia coli"])
        self.assertEqual(genus, 0)

    def test_genus_that_resolves_never_uses_the_taxid(self):
        acc, queries, genus = self.resolve("Labrys sp. R-92572", 3065634, {"Labrys": "GCF_LABRYS", "3065634": "GCF_OTHER"})
        self.assertEqual(acc, "GCF_LABRYS")
        self.assertEqual(queries, ["Labrys sp. R-92572", "Labrys"])
        self.assertEqual(genus, 0)

    def test_no_taxid_keeps_the_old_failure(self):
        acc, queries, genus = self.resolve("[Ruminococcus] torques", None, {"33039": "GCF_014287355.1"})
        self.assertIsNone(acc)
        self.assertEqual(queries, ["[Ruminococcus] torques", "[Ruminococcus]"])
        self.assertEqual(genus, 0)

    def test_override_wins_over_everything(self):
        self.r.overrides = {"[Ruminococcus] torques": "GCF_MANUAL"}
        acc, queries, _ = self.resolve("[Ruminococcus] torques", 33039, {"33039": "GCF_014287355.1"})
        self.assertEqual(acc, "GCF_MANUAL")
        self.assertEqual(queries, [])

    def test_resolve_all_passes_each_organisms_taxid(self):
        md = pd.DataFrame({"organism": ["[Ruminococcus] torques", "[Ruminococcus] torques", "Escherichia coli", "Bacillus firmis"],
                           "tax_id": [33039.0, 33039.0, float("nan"), 1396.0]})
        seen = {}
        with patch.object(self.r, "resolve_one", side_effect=lambda org, taxid=None: seen.setdefault(org, taxid) and None):
            self.r.resolve_all(md)
        self.assertEqual(seen, {"Bacillus firmis": 1396, "Escherichia coli": None, "[Ruminococcus] torques": 33039})

    def test_metadata_without_tax_id_column_passes_none(self):
        seen = {}
        with patch.object(self.r, "resolve_one", side_effect=lambda org, taxid=None: seen.setdefault(org, taxid) and None):
            self.r.resolve_all(pd.DataFrame({"organism": ["Escherichia coli"]}))
        self.assertEqual(seen, {"Escherichia coli": None})

    def test_genus_taxid_reads_the_lineage(self):
        done = subprocess.CompletedProcess([], 0, stdout=TAXONOMY_JSON, stderr="")
        with patch("subprocess.run", return_value=done) as run:
            self.assertEqual(ReferenceGenomeResolver._genus_taxid(2796450), 1386)
        self.assertEqual(run.call_args[0][0][:5], ["datasets", "summary", "taxonomy", "taxon", "2796450"])
        with patch("subprocess.run", return_value=subprocess.CompletedProcess([], 1, stdout="", stderr="no")):
            self.assertIsNone(ReferenceGenomeResolver._genus_taxid(1))


if __name__ == "__main__":
    unittest.main()
