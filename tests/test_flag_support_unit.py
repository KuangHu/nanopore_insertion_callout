"""Records of CLR samples whose reads could not be grouped by ZMW are marked read-level."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "flag_support_unit.py"
LOG = """\
2026-11-29 18:23:23,847 [INFO] cycle.preprocess.aligner: BAMRUN: kept the median-length subread of each ZMW, 17507/17507 reads
2026-11-29 18:23:44,749 [INFO] cycle.preprocess.aligner: HDF5RUN: kept the median-length subread of each ZMW, 75125/90984 reads
2026-11-29 18:30:00,000 [INFO] cycle.circle_detect.circle_finder: OTHER: mapping the median-length subread of each ZMW, 5/5 reads
"""


class TestFlagSupportUnit(unittest.TestCase):
    def run_script(self, out):
        subprocess.run([sys.executable, str(SCRIPT), "--log", str(out / "chunk.log"), "--records-dir", str(out / "is")],
                       check=True, capture_output=True)

    def test_units_and_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "chunk.log").write_text(LOG)
            for sample in ("BAMRUN", "HDF5RUN", "ONTRUN", "OTHER"):
                (out / "is" / sample).mkdir(parents=True)
                for suffix in ("", "_guide"):
                    (out / "is" / sample / f"{sample}_is_records{suffix}.json").write_text(json.dumps([{"sample_id": sample}]))
            self.run_script(out)
            got = {s: json.loads((out / "is" / s / f"{s}_is_records_guide.json").read_text())[0]
                   for s in ("BAMRUN", "HDF5RUN", "ONTRUN", "OTHER")}
            self.assertEqual((got["BAMRUN"]["support_unit"], got["BAMRUN"]["clr_reads_kept"]), ("read", "17507/17507"))
            self.assertEqual((got["HDF5RUN"]["support_unit"], got["HDF5RUN"]["clr_reads_kept"]), ("molecule", "75125/90984"))
            self.assertEqual((got["ONTRUN"]["support_unit"], got["ONTRUN"]["clr_reads_kept"]), ("molecule", None))
            # only the align step's line counts
            self.assertEqual(got["OTHER"]["support_unit"], "molecule")
            first = json.loads((out / "is" / "BAMRUN" / "BAMRUN_is_records.json").read_text())[0]
            self.assertEqual(first["support_unit"], "read")
            table = (out / "is" / "support_unit.tsv").read_text().splitlines()
            self.assertEqual(table[0], "sample_id\tsupport_unit\tclr_reads_kept")
            self.assertIn("BAMRUN\tread\t17507/17507", table)

    def test_running_again_gives_the_same_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "chunk.log").write_text(LOG)
            (out / "is" / "BAMRUN").mkdir(parents=True)
            path = out / "is" / "BAMRUN" / "BAMRUN_is_records_guide.json"
            path.write_text(json.dumps([{"sample_id": "BAMRUN"}]))
            self.run_script(out)
            once = path.read_bytes()
            self.run_script(out)
            self.assertEqual(path.read_bytes(), once)


if __name__ == "__main__":
    unittest.main()
