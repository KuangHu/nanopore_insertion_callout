"""A sample table's download_methods column gives a run its own method order; missing or empty, the default."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from cycle.download_manager.config import DEFAULT_DOWNLOAD_METHODS
from cycle.download_manager.sra_download import SRADownloader
from test_download_reads import FakeTools, fastq


def download(test, by_method, **columns):
    """download_batch over run SRR1 with the fake tools; columns are added to its metadata row."""
    tmp = tempfile.TemporaryDirectory()
    test.addCleanup(tmp.cleanup)
    out = Path(tmp.name)
    fake = FakeTools(out, by_method)
    with patch("shutil.which", return_value="/fake/kingfisher"):
        downloader = SRADownloader(output_dir=str(out))
    with patch("cycle.download_manager.sra_download.subprocess.run", side_effect=fake):
        table = downloader.download_batch(pd.DataFrame({"srr_accession": ["SRR1"], "total_bases": [10000],
                                                        **{k: [v] for k, v in columns.items()}}))
    return table.iloc[0], fake, downloader


class TestDownloadMethods(unittest.TestCase):
    def test_without_the_column_the_default_order_is_tried(self):
        row, fake, downloader = download(self, {})
        self.assertEqual(row["download_status"], "failed")
        self.assertEqual(fake.tried, DEFAULT_DOWNLOAD_METHODS)
        self.assertEqual(downloader.method_order["SRR1"], DEFAULT_DOWNLOAD_METHODS)
        self.assertEqual(downloader.attempts["SRR1"], DEFAULT_DOWNLOAD_METHODS)

    def test_an_empty_value_is_the_default_order(self):
        for empty in ("", float("nan"), " , "):
            row, fake, downloader = download(self, {}, download_methods=empty)
            self.assertEqual((row["download_status"], fake.tried), ("failed", DEFAULT_DOWNLOAD_METHODS), repr(empty))

    def test_the_given_order_is_tried(self):
        row, fake, downloader = download(self, {}, download_methods="prefetch, ena-ftp,aws-http")
        self.assertEqual(fake.tried, ["prefetch", "ena-ftp", "aws-http"])
        self.assertEqual(downloader.method_order["SRR1"], ["prefetch", "ena-ftp", "aws-http"])

    def test_the_given_order_stops_at_the_method_that_works(self):
        reads = {"SRR1.fastq.gz": fastq(2000, n=5)}
        row, fake, downloader = download(self, {"prefetch": reads, "ena-ftp": reads}, download_methods="ena-ftp,prefetch")
        self.assertEqual((row["download_status"], row["download_method"]), ("ok", "ena-ftp"))
        self.assertEqual(downloader.attempts["SRR1"], ["ena-ftp"])

    def test_an_unknown_method_fails_the_run_at_the_download_and_fetches_nothing(self):
        row, fake, downloader = download(self, {"aws-http": {"SRR1.fastq.gz": fastq(2000, n=5)}},
                                         download_methods="aws-http,bogus")
        self.assertEqual((row["download_status"], row["fastq_path"]), ("invalid_methods", ""))
        self.assertEqual(fake.calls, [])
        self.assertEqual((downloader.method_order["SRR1"], downloader.attempts["SRR1"]), (["aws-http", "bogus"], []))

    def test_an_unknown_method_leaves_the_other_runs_of_the_batch_alone(self):
        with tempfile.TemporaryDirectory() as tmp, patch("shutil.which", return_value="/fake/kingfisher"):
            downloader = SRADownloader(output_dir=tmp)
            calls = []
            with patch.object(downloader, "download_one", side_effect=lambda *a: calls.append(a) or None):
                table = downloader.download_batch(pd.DataFrame({
                    "srr_accession": ["SRR1", "SRR2", "SRR3"], "total_bases": [10, 20, 30],
                    "download_methods": ["bogus", "prefetch", ""]}))
        self.assertEqual(list(table["download_status"]), ["invalid_methods", "failed", "failed"])
        self.assertEqual(calls, [("SRR2", 20, ["prefetch"]), ("SRR3", 30, None)])


if __name__ == "__main__":
    unittest.main()
