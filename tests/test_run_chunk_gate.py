"""run_chunk.sh exits with the final gate's code: non-zero whenever a sample failed, with or without a memory retry."""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STEPS = ["run_pipeline.py", "run_orf_annotator.py", "run_element_evidence.py", "run_guide_finder.py",
         "run_partial_circle_batch.py", "run_evidence_slice.py", "disk_budget.py", "delete_sample_reads.py"]
# The gate stand-in takes the next line of gate_plan.txt: "<exit> <memory yes|no>", writes a one-sample status
# table that agrees with it, and exits with that code.
GATE = '''import sys
from pathlib import Path
out = Path(sys.argv[sys.argv.index("--out") + 1])
plan = out.parent / "gate_plan.txt"
lines = plan.read_text().splitlines()
code, memory = lines[0].split()
plan.write_text("\\n".join(lines[1:]) + "\\n")
status = "done" if code == "0" else "failed"
out.write_text("sample_id\\tstatus\\tfailed_step\\treason\\tmemory\\tmapping_rate\\tflag\\n"
               f"S\\t{status}\\t{'' if code == '0' else 'align'}\\t\\t{memory}\\t\\t\\n")
sys.exit(int(code))
'''


def run_chunk(plan):
    """Exit code of scripts/run_chunk.sh with every step stubbed and the gate following ``plan``."""
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        scripts = t / "code" / "scripts"
        scripts.mkdir(parents=True)
        shutil.copy(ROOT / "scripts" / "run_chunk.sh", scripts)
        for name in STEPS:
            (scripts / name).write_text("")
        (scripts / "chunk_status.py").write_text(GATE)
        (t / "bin").mkdir()
        (t / "bin" / "squeue").write_text("#!/bin/sh\nexit 1\n")  # no stale job folders are looked at
        (t / "bin" / "squeue").chmod(0o755)
        (t / "bin" / "python").symlink_to(sys.executable)
        (t / "samples.tsv").write_text("srr_accession\ttotal_bases\nS\t1000\n")
        chunk = t / "chunk"
        chunk.mkdir()
        (chunk / "gate_plan.txt").write_text("\n".join(plan) + "\n")
        env = dict(os.environ, PATH=f"{t / 'bin'}:{os.environ['PATH']}", CYCLE_CLUSTER="test", ISFINDER_FASTA="x",
                   TNP_HMM="x", KEEP_FAILED_DIR=str(t / "keep_failed"), DISK_LEDGER=str(t / "ledger"), DISK_BUDGET="1e12",
                   TMPDIR=str(t), LOCAL_MIN_FREE_GB="0", DISK_SAMPLE_SEC="1")  # the disk sampler's sleep holds the log pipe
        result = subprocess.run(["bash", str(scripts / "run_chunk.sh"), str(t / "samples.tsv"), str(chunk)],
                                env=env, capture_output=True, text=True, timeout=120)
        return result.returncode, (chunk / "chunk.log").read_text()


class TestRunChunkGate(unittest.TestCase):
    def test_failed_sample_without_retry(self):
        code, log = run_chunk(["1 no"])
        self.assertEqual(code, 1, log)
        self.assertIn("CHUNK_GATE_EXIT=1", log)
        self.assertNotIn("memory retry", log)

    def test_all_done(self):
        code, log = run_chunk(["0 no"])
        self.assertEqual(code, 0, log)
        self.assertIn("CHUNK_GATE_EXIT=0", log)

    def test_memory_retry(self):
        code, log = run_chunk(["1 yes", "0 no"])
        self.assertEqual(code, 0, log)
        self.assertIn("memory retry: 1 samples", log)
        code, log = run_chunk(["1 yes", "1 yes"])
        self.assertEqual(code, 1, log)
        self.assertIn("CHUNK_GATE_EXIT=1", log)


if __name__ == "__main__":
    unittest.main()
