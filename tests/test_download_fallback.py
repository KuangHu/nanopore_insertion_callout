"""When fasterq-dump fails on an NCBI .sra, fastq-dump writes the FASTQ, checked like any other."""

import gzip
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from cycle.download_manager.config import FASTQ_DUMP
from cycle.download_manager.sra_download import SRADownloader
from test_download_reads import FakeTools, fastq


class FallbackTools(FakeTools):
    """kingfisher extract (fasterq-dump) fails and leaves a partial file; fastq-dump writes plain FASTQ."""

    def __init__(self, out, by_method, fastq_dump_ok=True, **kwargs):
        super().__init__(out, by_method, **kwargs)
        self.fastq_dump_ok = fastq_dump_ok
        self.dumps = []

    def __call__(self, cmd, **kwargs):
        if isinstance(cmd, list) and cmd[:2] == ["kingfisher", "extract"]:
            self.calls.append(cmd)
            (self.out / "SRR1.fastq").write_text("partial")
            return subprocess.CompletedProcess(cmd, 3, "", "fasterq-dump quit with error code 3")
        if isinstance(cmd, list) and cmd[0] == "fastq-dump":
            self.calls.append(cmd)
            self.dumps.append((cmd, kwargs.get("cwd")))
            if not self.fastq_dump_ok:
                return subprocess.CompletedProcess(cmd, 1, "", "fastq-dump failed")
            for name, data in self.files.items():
                (Path(kwargs["cwd"]) / name[:-3]).write_bytes(gzip.decompress(data))
            return subprocess.CompletedProcess(cmd, 0, "", "")
        return super().__call__(cmd, **kwargs)


def download(test, by_method, total_bases, **tools):
    tmp = tempfile.TemporaryDirectory()
    test.addCleanup(tmp.cleanup)
    out = Path(tmp.name)
    fake = FallbackTools(out, by_method, **tools)
    with patch("shutil.which", return_value="/fake/kingfisher"):
        downloader = SRADownloader(output_dir=str(out))
    with patch("cycle.download_manager.sra_download.subprocess.run", side_effect=fake):
        table = downloader.download_batch(pd.DataFrame({"srr_accession": ["SRR1"], "total_bases": [total_bases]}))
    return out, table.iloc[0], fake


class TestFastqDumpFallback(unittest.TestCase):
    def test_fastq_dump_writes_the_fastq_when_fasterq_dump_fails(self):
        out, row, fake = download(self, {"aws-http": {"SRR1.fastq.gz": fastq(2000, n=5)}}, total_bases=10000)
        self.assertEqual((row["download_status"], row["download_method"], row["fastq_written"], row["fastq_bases"]),
                         ("ok", "aws-http", "fastq_dump", 10000))
        self.assertEqual(fake.dumps, [([*FASTQ_DUMP.split(), str(out / "SRR1.sra")], out)])
        self.assertEqual(sorted(p.name for p in out.iterdir()), ["SRR1.fastq.gz"])
        self.assertEqual(gzip.decompress((out / "SRR1.fastq.gz").read_bytes()), gzip.decompress(fastq(2000, n=5)))

    def test_a_fastq_dump_failure_goes_to_the_next_method(self):
        files = {"SRR1.fastq.gz": fastq(2000, n=5)}
        out, row, fake = download(self, {"aws-http": files, "prefetch": files}, total_bases=10000, fastq_dump_ok=False)
        self.assertEqual((row["download_status"], row["fastq_path"]), ("failed", ""))
        self.assertEqual(fake.tried, ["aws-http", "prefetch", "ena-ftp"])
        self.assertEqual(len(fake.dumps), 2)

    def test_the_fastq_dump_output_is_checked_against_the_file(self):
        out, row, _ = download(self, {"aws-http": {"SRR1.fastq.gz": fastq(2000, n=5)}}, total_bases=12000, file_bases=12000)
        self.assertEqual(row["download_status"], "count_mismatch")


if __name__ == "__main__":
    unittest.main()
