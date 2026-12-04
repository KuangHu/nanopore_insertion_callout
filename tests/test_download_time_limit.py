"""A run's download and its conversion each stop at 3 h, or 30 min per Gb of its metadata bases: the run is
failed as download_time or conversion_time, every process the command started is ended, its partial files
are removed, no other method is tried, and the next run of the chunk is downloaded. Real processes: stub
kingfisher, vdb-validate, sra-stat and vdb-dump on PATH; the slow ones leave a child that sleeps, as
kingfisher leaves aria2c or fasterq-dump."""

import csv
import gzip
import logging
import os
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from cycle.download_manager import sra_download
from cycle.download_manager.sra_download import SRADownloader, transfer_time_limit

ROOT = Path(__file__).resolve().parents[1]

# get: SLOWGET writes a partial .sra and its aria2 control file, then waits on a child; others write a .sra.
# extract: SLOWCONV writes a partial FASTQ and a fasterq-dump temporary folder, then waits on a child;
# others write five reads of 2,000 bases. A slow command's child pid goes to $STUB_PIDS/<run>.
KINGFISHER = r"""#!/bin/bash
sub=$1; shift
while [ $# -gt 0 ]; do
  case $1 in -r) acc=$2; shift ;; -m) method=$2; shift ;; --sra) acc=$(basename "$2" .sra); shift ;;
    --output-directory) out=$2; shift ;; esac
  shift
done
echo "$sub $acc $method" >> "$STUB_PIDS/calls.txt"
if [ "$sub" = get ]; then
  if [ "$acc" = SLOWGET ]; then
    head -c 1000 /dev/zero > "$out/$acc.sra"; echo control > "$out/$acc.sra.aria2"
    sleep 600 & echo $! > "$STUB_PIDS/$acc"; wait; exit 0
  fi
  echo sra > "$out/$acc.sra"; exit 0
fi
if [ "$acc" = SLOWCONV ]; then
  mkdir -p "$out/fasterq.tmp.node.1"; echo partial > "$out/$acc.fastq"
  sleep 600 & echo $! > "$STUB_PIDS/$acc"; wait; exit 0
fi
r=$(head -c 2000 /dev/zero | tr '\0' A); q=$(head -c 2000 /dev/zero | tr '\0' I)
for i in 1 2 3 4 5; do printf '@r%s\n%s\n+\n%s\n' $i "$r" "$q"; done | gzip > "$out/$acc.fastq.gz"
"""
TOOLS = {
    "kingfisher": KINGFISHER,
    "vdb-validate": "#!/bin/bash\nexit 0\n",
    "sra-stat": "#!/bin/bash\necho '<Run accession=\"X\" spot_count=\"5\" base_count=\"10000\" base_count_bio=\"10000\">'\n",
    "vdb-dump": "#!/bin/bash\necho 'SCHEMA : NCBI:SRA:Nanopore:db#1.0.1'\n",
}


def alive(pid: int) -> bool:
    """The process exists and is not a zombie."""
    try:
        return Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()[0] != "Z"
    except OSError:
        return False


class TestLimit(unittest.TestCase):
    def test_three_hours_or_thirty_minutes_per_gb(self):
        self.assertEqual([transfer_time_limit(b) for b in (None, "", float("nan"), 0, 4.48e9, 6e9, "8e9", 16.4e9)],
                         [10800, 10800, 10800, 10800, 10800, 10800, 14400, 29520])


class TestStoppedRuns(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.out, bin_dir, self.pids = self.tmp / "sra_downloads", self.tmp / "bin", self.tmp / "pids"
        bin_dir.mkdir()
        self.pids.mkdir()
        for name, text in TOOLS.items():
            (bin_dir / name).write_text(text)
            (bin_dir / name).chmod(0o755)
        for change in (patch.dict(os.environ, {"PATH": f"{bin_dir}:{os.environ['PATH']}", "STUB_PIDS": str(self.pids)}),
                       patch.object(sra_download, "TRANSFER_TIME_FLOOR", 3),
                       patch.object(sra_download, "TRANSFER_TIME_PER_GB", 60)):
            change.start()
            self.addCleanup(change.stop)

    def download(self, runs):
        """Limits: 3 s for a slow run (10,000 bases), 60 s for GOOD (1 Gb at 60 s a Gb), which a loaded node
        needs for its four stub commands."""
        downloader = SRADownloader(output_dir=str(self.out))
        with self.assertLogs("cycle.download_manager.sra_download", logging.INFO) as logs:
            started = time.monotonic()
            bases = [1e9 if run == "GOOD" else 10000 for run in runs]
            table = downloader.download_batch(pd.DataFrame({"srr_accession": runs, "total_bases": bases}))
            took = time.monotonic() - started
        table.to_csv(self.out / "download_status.tsv", sep="\t", index=False)  # as run_pipeline.py writes it
        (self.tmp / "chunk.log").write_text("\n".join(logs.output) + "\n")
        return table.set_index("srr_accession"), took

    def calls(self, run):
        return [line.split()[0::2] for line in (self.pids / "calls.txt").read_text().splitlines() if line.split()[1] == run]

    def child_ended(self, run):
        """The stub's child has ended by the time the download step returns."""
        return not alive(int((self.pids / run).read_text()))

    def test_a_download_past_its_limit(self):
        table, took = self.download(["SLOWGET", "GOOD"])
        self.assertEqual(list(table["download_status"]), ["download_time", "ok"])
        self.assertEqual(table.loc["SLOWGET", "fastq_path"], "")
        self.assertEqual(self.calls("SLOWGET"), [["get", "aws-http"]])  # no other method
        self.assertTrue(self.child_ended("SLOWGET"), "the download's child process is still running")
        self.assertEqual(sorted(p.name for p in self.out.iterdir()), ["GOOD.fastq.gz", "download_status.tsv"])
        self.assertLess(took, 300)  # not the stub child's 600 s

    def test_a_conversion_past_its_limit(self):
        table, took = self.download(["SLOWCONV", "GOOD"])
        self.assertEqual(list(table["download_status"]), ["conversion_time", "ok"])
        self.assertEqual(self.calls("SLOWCONV"), [["get", "aws-http"], ["extract"]])
        self.assertTrue(self.child_ended("SLOWCONV"), "the conversion's child process is still running")
        self.assertEqual(sorted(p.name for p in self.out.iterdir()), ["GOOD.fastq.gz", "download_status.tsv"])
        self.assertLess(took, 300)  # not the stub child's 600 s

    def test_the_gate_fails_the_run_at_download_with_the_reason_not_as_memory(self):
        self.download(["SLOWCONV", "GOOD"])
        (self.tmp / "samples.tsv").write_text("srr_accession\nSLOWCONV\nGOOD\n")
        gate = subprocess.run([sys.executable, str(ROOT / "scripts/chunk_status.py"), "--sample-list", str(self.tmp / "samples.tsv"),
                               "--chunk-dir", str(self.tmp), "--log", str(self.tmp / "chunk.log"), "--last-step", "download"],
                              capture_output=True, text=True)
        with open(self.tmp / "sample_status.tsv") as handle:
            rows = {r["sample_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(gate.returncode, 1, gate.stderr)
        self.assertEqual([rows["SLOWCONV"][k] for k in ("status", "failed_step", "reason", "memory")],
                         ["failed", "download", "download_status conversion_time", "no"])
        self.assertEqual(rows["GOOD"]["status"], "done")


if __name__ == "__main__":
    unittest.main()
