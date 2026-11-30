"""The download step leaves no aria2 control files and no .sra beside the FASTQ."""

import gzip
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cycle.download_manager.sra_download import SRADownloader


class TestAria2Cleanup(unittest.TestCase):
    def test_control_file_and_sra_are_removed_and_fastq_kept(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            reads = gzip.compress(f"@r\n{'A' * 1500}\n+\n{'I' * 1500}\n".encode())

            def tools(cmd, **kwargs):
                if cmd[:2] == ["kingfisher", "get"]:
                    (out / "SRR1.sra").write_bytes(b"sra")
                    (out / "SRR1.sra.aria2").write_bytes(b"control")
                elif cmd[0] == "sra-stat":
                    return subprocess.CompletedProcess(cmd, 0, '<Run accession="SRR1" base_count="1500" base_count_bio="1500">', "")
                elif cmd[:2] == ["kingfisher", "extract"]:
                    (out / "SRR1.fastq.gz").write_bytes(reads)
                return subprocess.CompletedProcess(cmd, 0, "", "")

            with patch("shutil.which", return_value="/fake/kingfisher"):
                downloader = SRADownloader(output_dir=str(out))
            with patch("cycle.download_manager.sra_download.subprocess.run", side_effect=tools):
                result = downloader.download_one("SRR1")
            self.assertEqual(result, out / "SRR1.fastq.gz")
            self.assertEqual(sorted(p.name for p in out.iterdir()), ["SRR1.fastq.gz"])


if __name__ == "__main__":
    unittest.main()
