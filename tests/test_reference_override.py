"""Manual reference overrides: config/reference_overrides.tsv sets an organism's reference by its exact name, and
run_chunk.sh passes the table to every pipeline step that resolves references."""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cycle.preprocess.reference_genome import ReferenceGenomeResolver
from test_run_chunk_gate import GATE, STEPS

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "config" / "reference_overrides.tsv"
ENTERITIDIS = "Salmonella enterica subsp. enterica serovar Enteritidis"


class TestOverrideTable(unittest.TestCase):
    def resolver(self, tmp):
        with patch("shutil.which", return_value="/fake"):
            return ReferenceGenomeResolver(output_dir=tmp, override_tsv=TABLE)

    def resolve(self, organism):
        """(accession resolved, names queried at NCBI) with the queries, the size check and the download stubbed."""
        with tempfile.TemporaryDirectory() as tmp:
            fai = Path(tmp) / "g.fna.fai"
            fai.write_text("chr\t5000000\t0\t80\t81\n")
            r = self.resolver(tmp)
            queried = []

            def query(name, reference=True):
                queried.append(name)
                return "GCF_QUERIED"

            def download(accession):
                return {"accession": accession, "fasta": Path(tmp) / "g.fna", "fai": fai}

            with patch.object(r, "_query_taxon", side_effect=query), \
                 patch.object(ReferenceGenomeResolver, "_length", return_value=5_000_000), \
                 patch.object(r, "_download", side_effect=download):
                info = r.resolve_one(organism)
        return info["accession"], queried

    def test_the_table_holds_enteritidis_and_lk5_only(self):
        # spec change (user 2026-12-08): the strain LK5 gets the Enteritidis genome too. Its taxid has no genome and
        # the species in its lineage (S. enterica) gives the Typhimurium genome GCF_000006945.2
        lines = TABLE.read_text().splitlines()
        self.assertEqual(lines, ["organism\taccession", f"{ENTERITIDIS}\tGCF_000009505.1",
                                 f"{ENTERITIDIS} str. LK5\tGCF_000009505.1"])

    def test_enteritidis_takes_the_override_without_an_ncbi_query(self):
        for name in (ENTERITIDIS, f"{ENTERITIDIS} str. LK5"):  # LK5: spec change (user 2026-12-08)
            self.assertEqual(self.resolve(name), ("GCF_000009505.1", []))

    def test_other_names_are_looked_up_as_before(self):
        # LK5 left this list with the spec change of 2026-12-08; other Enteritidis strains resolve by their name
        for name in (f"{ENTERITIDIS} str. CDC_2010K_0968", "Salmonella enterica subsp. enterica serovar Typhimurium",
                     "Salmonella enterica", "Escherichia coli"):
            self.assertEqual(self.resolve(name), ("GCF_QUERIED", [name]))


class TestRunChunkPassesTheTable(unittest.TestCase):
    def test_every_step_with_the_reference_folder_gets_the_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            code = t / "code"
            (code / "scripts").mkdir(parents=True)
            shutil.copy(ROOT / "scripts" / "run_chunk.sh", code / "scripts")
            for name in STEPS:
                (code / "scripts" / name).write_text("")
            calls = t / "calls.txt"  # run_pipeline.py stand-in: one line of arguments per call
            (code / "scripts" / "run_pipeline.py").write_text(
                f"import sys\nopen({str(calls)!r}, 'a').write(' '.join(sys.argv[1:]) + '\\n')\n")
            (code / "scripts" / "chunk_status.py").write_text(GATE)
            (t / "bin").mkdir()
            (t / "bin" / "squeue").write_text("#!/bin/sh\nexit 1\n")
            (t / "bin" / "squeue").chmod(0o755)
            (t / "bin" / "python").symlink_to(sys.executable)
            (t / "samples.tsv").write_text("srr_accession\ttotal_bases\nS\t1000\n")
            chunk = t / "chunk"
            chunk.mkdir()
            (chunk / "gate_plan.txt").write_text("0 no\n")
            env = dict(os.environ, PATH=f"{t / 'bin'}:{os.environ['PATH']}", CYCLE_CLUSTER="test", ISFINDER_FASTA="x",
                       TNP_HMM="x", KEEP_FAILED_DIR=str(t / "keep_failed"), DISK_LEDGER=str(t / "ledger"),
                       DISK_BUDGET="1e12", TMPDIR=str(t), LOCAL_MIN_FREE_GB="0", DISK_SAMPLE_SEC="1")
            result = subprocess.run(["bash", str(code / "scripts" / "run_chunk.sh"), str(t / "samples.tsv"), str(chunk)],
                                    env=env, capture_output=True, text=True, timeout=120)
            log = (chunk / "chunk.log").read_text()
            lines = calls.read_text().splitlines()
        self.assertEqual(result.returncode, 0, log)
        with_refs = [line for line in lines if "--ref-dir" in line and "--steps download" not in line]
        self.assertEqual(len(with_refs), 3, lines)  # resolve and index, align, sniffles circle format
        for line in with_refs:
            self.assertIn(f"--override-tsv {code}/config/reference_overrides.tsv", line)
        self.assertTrue(any("--steps resolve index" in line for line in with_refs))


if __name__ == "__main__":
    unittest.main()
