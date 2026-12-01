"""The chunk gate trusts outputs, not exit codes."""

import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


class TestChunkStatus(unittest.TestCase):
    def test_gate(self):
        with tempfile.TemporaryDirectory() as tmp:
            c = Path(tmp)
            write(c / "samples.tsv", "srr_accession\nDONE\nNOREC\nKILLED\nSHORT\nMETA\n")
            write(c / "sra_downloads/excluded_samples.tsv", "sample_id\torganism\treason\nMETA\tpig metagenome\tmetagenome\n")
            write(c / "sra_downloads/download_status.tsv",
                  "srr_accession\tdownload_status\nDONE\tok\nNOREC\tok\nKILLED\tok\nSHORT\tshort_reads\n")
            write(c / "alignments/alignment_status.tsv",
                  "sample_id\tstatus\tmapping_rate\nDONE\tok\t0.93\nNOREC\tok\t0.01\nKILLED\tfailed\t\n")
            for s in ("DONE", "NOREC"):
                write(c / f"alignments/{s}.sorted.bam", "x")
                write(c / f"sniffles_output/{s}/{s}.table.txt", "UUID\n")
                write(c / f"evidence_slices/{s}/SLICE_OK", "md5\n")
            write(c / "circle_output/DONE/DONE_circle_summary.tsv", "is_uuid\nu1\n")
            write(c / "circle_output/NOREC/NOREC_circle_summary.tsv", "is_uuid\n")  # no element: nothing more needed
            fmt = c / "is_formatter_output/DONE"
            write(fmt / "DONE_is_records.json", json.dumps([{"is_id": "u1"}]))
            write(fmt / "DONE_is_records_annotated.json", json.dumps([{"is_id": "u1", "boundary_convention": "as_called"}]))
            write(fmt / "DONE_is_records_guide.json", "[]")
            write(c / "partial_circle_output/DONE/complete.json", "{}")
            write(c / "chunk.log", "Alignment pipeline failed for KILLED: died with <Signals.SIGPIPE: 13>\n")
            result = subprocess.run([sys.executable, str(ROOT / "scripts/chunk_status.py"), "--sample-list", str(c / "samples.tsv"),
                                     "--chunk-dir", str(c), "--log", str(c / "chunk.log")], capture_output=True, text=True)
            table = {r["sample_id"]: r for r in csv.DictReader(open(c / "sample_status.tsv"), delimiter="\t")}
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual((table["DONE"]["status"], table["NOREC"]["status"], table["SHORT"]["status"]), ("done", "done", "excluded"))
        self.assertEqual((table["KILLED"]["status"], table["KILLED"]["failed_step"], table["KILLED"]["memory"]), ("failed", "align", "yes"))
        self.assertEqual((table["META"]["status"], table["META"]["reason"]), ("excluded", "metagenome"))
        self.assertEqual((table["DONE"]["flag"], table["NOREC"]["flag"]), ("", "reference_mismatch"))

    def test_step_range(self):
        """A run without evidence slices passes through the partial-circle step and fails at the slice;
        a rerun from slices (no download, alignment or Sniffles output of its own) passes from circle on."""
        with tempfile.TemporaryDirectory() as tmp:
            c = Path(tmp)
            write(c / "samples.tsv", "srr_accession\nS\n")
            write(c / "alignments/alignment_status.tsv", "sample_id\tstatus\tmapping_rate\nS\tok\t0.9\n")
            write(c / "alignments/S.sorted.bam", "x")
            write(c / "sniffles_output/S/S.table.txt", "UUID\n")
            write(c / "circle_output/S/S_circle_summary.tsv", "is_uuid\n")

            def gate(*options):
                return subprocess.run([sys.executable, str(ROOT / "scripts/chunk_status.py"), "--sample-list", str(c / "samples.tsv"),
                                       "--chunk-dir", str(c), *options], capture_output=True, text=True).returncode

            self.assertEqual(gate(), 1)
            self.assertEqual(gate("--last-step", "partial"), 0)
            (c / "alignments/S.sorted.bam").unlink()
            self.assertEqual(gate("--last-step", "partial"), 1)
            self.assertEqual(gate("--first-step", "circle", "--last-step", "partial"), 0)

    def test_long_field(self):
        """A circle summary field above csv's default limit (131,072 characters) is read, not a crash."""
        with tempfile.TemporaryDirectory() as tmp:
            c = Path(tmp)
            write(c / "samples.tsv", "srr_accession\nS\n")
            write(c / "alignments/alignment_status.tsv", "sample_id\tstatus\tmapping_rate\nS\tok\t0.9\n")
            write(c / "alignments/S.sorted.bam", "x")
            write(c / "sniffles_output/S/S.table.txt", "UUID\n")
            write(c / "circle_output/S/S_circle_summary.tsv", "is_uuid\tsupport_read_ids\nu1\t" + ",".join(["read"] * 40000) + "\n")
            result = subprocess.run([sys.executable, str(ROOT / "scripts/chunk_status.py"), "--sample-list", str(c / "samples.tsv"),
                                     "--chunk-dir", str(c), "--last-step", "format"], capture_output=True, text=True)
            table = {r["sample_id"]: r for r in csv.DictReader(open(c / "sample_status.tsv"), delimiter="\t")}
        self.assertGreater(len(",".join(["read"] * 40000)), 131072)
        self.assertNotIn("Traceback", result.stderr)
        self.assertEqual((result.returncode, table["S"]["status"], table["S"]["failed_step"]), (1, "failed", "format"))


if __name__ == "__main__":
    unittest.main()
