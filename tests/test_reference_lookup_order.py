"""Reference lookup order and lookup errors: override, name, the sample's taxid (then the species in its lineage),
genus (then the genus in the taxid's lineage). Only a clean empty answer from NCBI counts as not found; a lookup error
is retried and, if it persists, fails the organism's samples at the reference step instead of falling back."""

import csv
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from cycle.preprocess import reference_genome as rg
from cycle.preprocess.reference_genome import ReferenceGenomeResolver, ReferenceLookupError

ROOT = Path(__file__).resolve().parents[1]
NO_DATA = "Error: The taxonomy name 'X' (taxid: 1) is valid, but no genome data is currently available for this taxon."
NOT_EXACT = "Error: The taxonomy name 'X' is not exact. Try using one of the suggested taxids: Y (species, taxid: 2)"
AMBIGUOUS = "Error: The taxonomy name 'X' is an exact match for more than one taxid. Please select one of these taxids"
GATEWAY = 'Error: [gateway] Post "https://api.example/genome/dataset_report": giving up after 11 attempt(s)'
LINEAGE = {"77": {"species": 50, "genus": 500}}


def genome(accession):
    return (0, json.dumps({"accession": accession, "assembly_info": {"assembly_level": "Complete Genome"}}) + "\n", "")


class FakeDatasets:
    """``datasets summary`` stand-in: answers by taxon (a list is consumed one answer per call, the last one
    repeating); a taxon without an answer has no genome data. Lineages from LINEAGE."""

    def __init__(self, answers):
        self.answers, self.asked = answers, []

    def __call__(self, cmd, **kw):
        if cmd[:3] == ["datasets", "summary", "taxonomy"]:
            ranks = {r: {"id": i, "name": r} for r, i in LINEAGE.get(cmd[4], {}).items()}
            return subprocess.CompletedProcess(cmd, 0, json.dumps({"taxonomy": {"classification": ranks}}) + "\n", "")
        taxon = cmd[4]
        self.asked.append(taxon if "--reference" in cmd else f"{taxon} (all)")
        answer = self.answers.get(taxon, (1, "", NO_DATA))
        if isinstance(answer, list):
            answer = answer.pop(0) if len(answer) > 1 else answer[0]
        if answer == "timeout":
            raise subprocess.TimeoutExpired(cmd, 60)
        rc, out, err = answer
        return subprocess.CompletedProcess(cmd, rc, out, err)


class Base(unittest.TestCase):
    def resolve(self, organism, answers, taxid=None, overrides=None):
        """(accession or None, step, taxa asked, waits slept)."""
        with tempfile.TemporaryDirectory() as tmp:
            fai = Path(tmp) / "g.fna.fai"
            fai.write_text("chr\t5000000\t0\t80\t81\n")
            with patch("shutil.which", return_value="/fake"):
                r = ReferenceGenomeResolver(output_dir=tmp)
            r.overrides = overrides or {}
            fake, waits = FakeDatasets(answers), []
            with patch.object(rg.subprocess, "run", side_effect=fake), patch.object(rg.time, "sleep", waits.append), \
                 patch.object(ReferenceGenomeResolver, "_length", return_value=5_000_000), \
                 patch.object(r, "_download", side_effect=lambda acc: {"accession": acc, "fasta": Path(tmp) / "g.fna",
                                                                       "fai": fai}):
                info = r.resolve_one(organism, taxid)
        return (info or {}).get("accession"), r.resolved_by.get(organism), fake.asked, waits


class TestLookupOrder(Base):
    def test_a_name_that_resolves_is_the_only_query(self):
        self.assertEqual(self.resolve("Escherichia coli", {"Escherichia coli": genome("GCF_N")}, taxid=77),
                         ("GCF_N", "name", ["Escherichia coli"], []))

    def test_the_override_needs_no_query(self):
        self.assertEqual(self.resolve("X y", {}, taxid=77, overrides={"X y": "GCF_O"}), ("GCF_O", "override", [], []))

    def test_the_taxid_comes_before_the_genus(self):
        acc, step, asked, _ = self.resolve("Bacillus sp. T1", {"77": genome("GCF_T"), "Bacillus": genome("GCF_G")}, 77)
        self.assertEqual((acc, step), ("GCF_T", "taxid"))
        self.assertEqual(asked, ["Bacillus sp. T1", "Bacillus sp. T1 (all)", "77"])

    def test_the_species_in_the_taxid_lineage(self):
        acc, step, asked, _ = self.resolve("Bacillus cereus str. Z", {"50": genome("GCF_S"), "Bacillus": genome("GCF_G")}, 77)
        self.assertEqual((acc, step), ("GCF_S", "taxid species"))
        self.assertNotIn("Bacillus", asked)

    def test_the_genus_when_the_taxid_and_its_species_have_none(self):
        acc, step, asked, _ = self.resolve("Bacillus sp. T1", {"Bacillus": genome("GCF_G")}, 77)
        self.assertEqual((acc, step), ("GCF_G", "genus"))
        self.assertEqual(asked[-1], "Bacillus")

    def test_the_genus_of_the_taxid_when_the_name_has_no_usable_genus(self):
        acc, step, _, _ = self.resolve("[Clostridium] scindens", {"500": genome("GCF_L")}, 77)
        self.assertEqual((acc, step), ("GCF_L", "taxid genus"))

    def test_without_a_taxid_the_name_then_the_genus_as_before(self):
        acc, step, asked, _ = self.resolve("Bacillus sp. T1", {"Bacillus": genome("GCF_G")})
        self.assertEqual((acc, step), ("GCF_G", "genus"))
        self.assertEqual(asked, ["Bacillus sp. T1", "Bacillus sp. T1 (all)", "Bacillus"])

    def test_without_reference_assembly_the_name_query_asks_for_all(self):
        # --reference finds none (clean, empty); the query for all assemblies finds one: still the name, as before
        acc, step, asked, _ = self.resolve("Vibrio x", {"Vibrio x": [(0, "", ""), genome("GCA_ALL")]})
        self.assertEqual((acc, step, asked), ("GCA_ALL", "name", ["Vibrio x", "Vibrio x (all)"]))

    def test_clean_not_found_answers_fall_through(self):
        for answer in ((1, "", NO_DATA), (1, "", NOT_EXACT), (1, "", AMBIGUOUS), (0, "", "")):
            with self.subTest(answer=answer[2][:40]):
                acc, step, _, waits = self.resolve("Bacillus sp. T1", {"Bacillus sp. T1": answer, "Bacillus": genome("GCF_G")})
                self.assertEqual((acc, step, waits), ("GCF_G", "genus", []))


class TestLookupErrors(Base):
    def test_a_persistent_error_is_retried_and_never_falls_back(self):
        for answer in ((1, "", GATEWAY), (2, "", "panic: runtime error: invalid memory address"), (1, "", ""), "timeout"):
            with self.subTest(answer=str(answer)[:40]):
                with self.assertRaises(ReferenceLookupError):
                    self.resolve("Bacillus sp. T1", {"Bacillus sp. T1": answer, "Bacillus": genome("GCF_G")}, 77)

    def test_the_retries_wait_and_nothing_else_is_asked(self):
        waits, fake = [], FakeDatasets({"Bacillus sp. T1": (1, "", GATEWAY), "Bacillus": genome("GCF_G")})
        with tempfile.TemporaryDirectory() as tmp:
            with patch("shutil.which", return_value="/fake"):
                r = ReferenceGenomeResolver(output_dir=tmp)
            with patch.object(rg.subprocess, "run", side_effect=fake), patch.object(rg.time, "sleep", waits.append):
                with self.assertRaisesRegex(ReferenceLookupError, "gateway"):
                    r.resolve_one("Bacillus sp. T1", 77)
        self.assertEqual(waits, list(rg.RETRY_WAITS))
        self.assertEqual(fake.asked, ["Bacillus sp. T1"] * (len(rg.RETRY_WAITS) + 1))

    def test_an_error_that_clears_resolves_as_usual(self):
        self.assertEqual(self.resolve("Escherichia coli", {"Escherichia coli": [(1, "", GATEWAY), genome("GCF_N")]}),
                         ("GCF_N", "name", ["Escherichia coli", "Escherichia coli"], [rg.RETRY_WAITS[0]]))

    def test_an_error_in_the_lineage_is_a_lookup_error(self):
        def lineage_error(cmd, **kw):
            if cmd[:3] == ["datasets", "summary", "taxonomy"]:
                return subprocess.CompletedProcess(cmd, 1, "", GATEWAY)
            return subprocess.CompletedProcess(cmd, 1, "", NO_DATA)
        with tempfile.TemporaryDirectory() as tmp:
            with patch("shutil.which", return_value="/fake"):
                r = ReferenceGenomeResolver(output_dir=tmp)
            with patch.object(rg.subprocess, "run", side_effect=lineage_error), patch.object(rg.time, "sleep"):
                with self.assertRaises(ReferenceLookupError):
                    r.resolve_one("Bacillus sp. T1", 77)


class TestResolveAll(unittest.TestCase):
    def test_taxids_go_to_the_lookup_and_errors_are_recorded(self):
        meta = pd.DataFrame({"organism": ["A b", "A b", "C d", "E f"], "tax_id": [11, 12, 22, None]})
        seen = {}

        def one(org, taxid=None):
            seen[org] = taxid
            if org == "C d":
                raise ReferenceLookupError("taxon C d: exit 1: gateway")
            return {"accession": "GCF_1", "fasta": "f", "fai": "i"}

        with tempfile.TemporaryDirectory() as tmp:
            with patch("shutil.which", return_value="/fake"):
                r = ReferenceGenomeResolver(output_dir=tmp)
            with patch.object(r, "resolve_one", side_effect=one):
                results = r.resolve_all(meta)
        self.assertEqual(seen, {"A b": 11, "C d": 22, "E f": None})
        self.assertIsNone(results["C d"])
        self.assertEqual(r.lookup_failed, {"C d": "taxon C d: exit 1: gateway"})


class TestPipelineAndGate(unittest.TestCase):
    def test_a_lookup_failure_fails_its_samples_at_the_reference_step(self):
        spec = importlib.util.spec_from_file_location("run_pipeline", ROOT / "scripts" / "run_pipeline.py")
        pipeline = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(pipeline)

        class Resolver:
            def __init__(self, output_dir, override_tsv=None):
                Path(output_dir).mkdir(parents=True, exist_ok=True)
                self.refused, self.lookup_failed = {}, {"C d": "taxon C d: exit 1: gateway"}
                self.resolved_by = {"A b": "taxid"}

            def resolve_all(self, metadata):
                return {"A b": {"accession": "GCF_1", "fasta": Path("f.fna"), "fai": None}, "C d": None}

        with tempfile.TemporaryDirectory() as tmp:
            c = Path(tmp)
            (c / "samples.tsv").write_text("srr_accession\torganism\nS1\tA b\nS2\tC d\n")
            argv = ["run_pipeline.py", "--metadata", str(c / "samples.tsv"), "--fastq-dir", str(c / "sra_downloads"),
                    "--ref-dir", str(c / "reference_genomes"), "--align-dir", str(c / "alignments"), "--steps", "resolve"]
            with patch.object(sys, "argv", argv), patch.object(pipeline, "ReferenceGenomeResolver", Resolver):
                pipeline.main()
            ref = c / "reference_genomes"
            status = list(csv.DictReader(open(ref / "resolve_status.tsv"), delimiter="\t"))
            failed = list(csv.DictReader(open(ref / "lookup_failed.tsv"), delimiter="\t"))
            self.assertEqual([(r["organism"], r["accession"], r["resolved_by"]) for r in status], [("A b", "GCF_1", "taxid")])
            self.assertEqual(failed, [{"organism": "C d", "reason": "taxon C d: exit 1: gateway"}])

            (c / "sra_downloads").mkdir()
            (c / "sra_downloads" / "download_status.tsv").write_text("srr_accession\tdownload_status\nS1\tok\nS2\tok\n")
            result = subprocess.run([sys.executable, str(ROOT / "scripts/chunk_status.py"), "--sample-list",
                                     str(c / "samples.tsv"), "--chunk-dir", str(c), "--last-step", "align"],
                                    capture_output=True, text=True)
            table = {r["sample_id"]: r for r in csv.DictReader(open(c / "sample_status.tsv"), delimiter="\t")}
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual((table["S2"]["status"], table["S2"]["failed_step"], table["S2"]["reason"]),
                         ("failed", "reference", "reference lookup failed: taxon C d: exit 1: gateway"))
        self.assertEqual((table["S1"]["status"], table["S1"]["failed_step"]), ("failed", "align"))  # no BAM here


if __name__ == "__main__":
    unittest.main()
