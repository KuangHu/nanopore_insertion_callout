"""Downloads: each NCBI .sra is checked and its FASTQ must hold the bases the file counts; the
metadata's total_bases is only compared. Runs labelled long-read that hold short reads are
refused; long reads split over _1/_2 are joined."""

import gzip
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from cycle.download_manager.config import SUBREAD_DUMP
from cycle.download_manager.sra_download import SRADownloader
from cycle.utils import find_fastq


def fastq(length, n=5, tag="r"):
    return gzip.compress("".join(f"@{tag}{i}\n{'A' * length}\n+\n{'I' * length}\n" for i in range(n)).encode())


def bases(files):
    return sum(len(line) for data in files.values() for line in gzip.decompress(data).decode().splitlines()[1::4])


class FakeTools:
    """kingfisher, vdb-validate, sra-stat, vdb-dump and the subread dump, for run SRR1.

    by_method: method -> the FASTQ files (name -> bytes) its download gives, or None when the
    download fails. file_bases: the bases sra-stat counts for the reads written (base_count_bio
    minus base_count_bio_bad, which is ``bad``). invalid: methods whose .sra fails vdb-validate.
    """

    def __init__(self, out, by_method, file_bases=None, schema="NCBI:SRA:Nanopore:db", bad=0, invalid=()):
        self.out, self.by_method, self.schema, self.bad, self.invalid = out, by_method, schema, bad, invalid
        self.file_bases = file_bases
        self.tried, self.calls, self.files = [], [], {}

    def __call__(self, cmd, **kwargs):
        self.calls.append(cmd)
        done = subprocess.CompletedProcess(cmd, 0, "", "")
        if isinstance(cmd, str):  # the subread dump: fastq-dump ... | pigz > pending
            Path(cmd.rsplit("> ", 1)[1]).write_bytes(self.files["SRR1.fastq.gz"])
            return done
        if cmd[:2] == ["kingfisher", "get"]:
            method = cmd[cmd.index("-m") + 1]
            self.tried.append(method)
            self.files = self.by_method.get(method)
            if self.files is None:
                return subprocess.CompletedProcess(cmd, 1, "", "failed")
            if cmd[cmd.index("-f") + 1] == "sra":
                (self.out / "SRR1.sra").write_bytes(b"sra")
            else:  # ENA gives FASTQ files
                for name, data in self.files.items():
                    (self.out / name).write_bytes(data)
            return done
        if cmd[0] == "vdb-validate":
            return subprocess.CompletedProcess(cmd, 3 if self.tried[-1] in self.invalid else 0, "", "")
        if cmd[0] == "sra-stat":
            counted = bases(self.files) if self.file_bases is None else self.file_bases
            return subprocess.CompletedProcess(cmd, 0, f'<Run accession="SRR1" spot_count="9" base_count="{3 * counted}" '
                                               f'base_count_bio="{counted + self.bad}" base_count_bio_bad="{self.bad}">', "")
        if cmd[0] == "vdb-dump":
            return subprocess.CompletedProcess(cmd, 0, f"SCHEMA : {self.schema}#1.0.1\n", "")
        if cmd[:2] == ["kingfisher", "extract"]:
            for name, data in self.files.items():
                (self.out / name).write_bytes(data)
            return done
        raise AssertionError(f"unexpected command {cmd}")


def download(test, by_method, total_bases=None, methods=None, **tools):
    tmp = tempfile.TemporaryDirectory()
    test.addCleanup(tmp.cleanup)
    out = Path(tmp.name)
    fake = FakeTools(out, by_method, **tools)
    with patch("shutil.which", return_value="/fake/kingfisher"):
        downloader = SRADownloader(output_dir=str(out), methods=methods)
    with patch("cycle.download_manager.sra_download.subprocess.run", side_effect=fake):
        metadata = {"srr_accession": ["SRR1"]} if total_bases is None else {"srr_accession": ["SRR1"], "total_bases": [total_bases]}
        table = downloader.download_batch(pd.DataFrame(metadata))
    return out, table.iloc[0], fake


class TestDownloadedReads(unittest.TestCase):
    def test_short_read_mates_are_refused(self):
        out, row, _ = download(self, {"aws-http": {"SRR1_1.fastq.gz": fastq(301), "SRR1_2.fastq.gz": fastq(301)}})
        self.assertEqual((row["download_status"], row["fastq_path"]), ("short_reads", ""))

    def test_short_reads_in_one_file_are_refused(self):
        out, row, _ = download(self, {"aws-http": {"SRR1_subreads.fastq.gz": fastq(151)}})
        self.assertEqual(row["download_status"], "short_reads")

    def test_long_read_mates_are_joined_as_single_end_reads(self):
        files = {"SRR1_1.fastq.gz": fastq(5000, 3, "a"), "SRR1_2.fastq.gz": fastq(4000, 2, "b")}
        out, row, _ = download(self, {"aws-http": files})
        self.assertEqual((row["download_status"], row["fastq_path"]), ("ok", str(out / "SRR1.fastq.gz")))
        self.assertEqual(sorted(p.name for p in out.iterdir()), ["SRR1.fastq.gz"])
        names = gzip.decompress((out / "SRR1.fastq.gz").read_bytes()).decode().splitlines()[::4]
        self.assertEqual(names, ["@a0", "@a1", "@a2", "@b0", "@b1"])
        self.assertEqual(find_fastq(out, "SRR1"), out / "SRR1.fastq.gz")


class TestDownloadCounts(unittest.TestCase):
    def test_bases_equal_to_the_file_pass_and_the_ratio_to_the_metadata_is_recorded(self):
        out, row, _ = download(self, {"aws-http": {"SRR1.fastq.gz": fastq(2000, n=5)}}, total_bases=12000)
        self.assertEqual(row["download_status"], "ok")
        self.assertEqual((row["fastq_bases"], row["file_bases"], row["bases_to_metadata"], row["fastq_written"]),
                         (10000, 10000, "0.8333", "fasterq_dump"))
        self.assertEqual(sorted(p.name for p in out.iterdir()), ["SRR1.fastq.gz"])  # the .sra is removed

    def test_bases_differing_from_the_file_fail_and_no_other_method_is_tried(self):
        out, row, fake = download(self, {"aws-http": {"SRR1.fastq.gz": fastq(2000, n=5)},
                                         "ena-ftp": {"SRR1.fastq.gz": fastq(2000, n=6)}},
                                  total_bases=12000, file_bases=12000)
        self.assertEqual((row["download_status"], row["fastq_path"]), ("count_mismatch", ""))
        self.assertEqual(fake.tried, ["aws-http"])

    def test_a_damaged_sra_is_downloaded_again_by_the_next_method(self):
        files = {"SRR1.fastq.gz": fastq(2000, n=5)}
        out, row, fake = download(self, {"aws-http": files, "prefetch": files}, total_bases=10000, invalid=("aws-http",))
        self.assertEqual((row["download_status"], row["download_method"]), ("ok", "prefetch"))
        self.assertEqual(fake.tried, ["aws-http", "prefetch"])

    def test_pacbio_hdf5_runs_give_their_subreads(self):
        files = {"SRR1.fastq.gz": fastq(2000, n=5)}
        out, row, fake = download(self, {"aws-http": files}, total_bases=40000,
                                  schema="NCBI:SRA:PacBio:smrt:db", bad=700)
        self.assertEqual((row["download_status"], row["fastq_written"], row["file_bases"], row["bases_to_metadata"]),
                         ("ok", "pacbio_subreads", 10000, "0.2500"))
        dumps = [c for c in fake.calls if isinstance(c, str)]
        self.assertEqual(len(dumps), 1)
        self.assertIn(f"{SUBREAD_DUMP} {out / 'SRR1.sra'} |", dumps[0])
        self.assertFalse([c for c in fake.calls if c[:2] == ["kingfisher", "extract"]])
        self.assertEqual(sorted(p.name for p in out.iterdir()), ["SRR1.fastq.gz"])

    def test_an_ena_fastq_is_checked_against_the_metadata(self):
        files = {"SRR1.fastq.gz": fastq(2000, n=5)}
        _, row, _ = download(self, {"ena-ftp": files}, total_bases=10000, methods=["ena-ftp"])
        self.assertEqual((row["download_status"], row["fastq_written"], row["file_bases"]), ("ok", "ena_fastq", ""))
        _, row, _ = download(self, {"ena-ftp": files}, total_bases=12000, methods=["ena-ftp"])
        self.assertEqual(row["download_status"], "count_mismatch")

    def test_a_file_cut_short_fails(self):
        out, row, _ = download(self, {"aws-http": {"SRR1.fastq.gz": fastq(2000, n=50)[:-200]}},
                               total_bases=100000, file_bases=100000)
        self.assertEqual(row["download_status"], "failed")


class TestDownloadRetry(unittest.TestCase):
    """A method whose download is unusable is followed by the next method."""

    def test_cut_short_then_whole(self):
        _, row, fake = download(self, {"prefetch": {"SRR1.fastq.gz": fastq(2000, n=5)[:-30]},
                                       "aws-http": {"SRR1.fastq.gz": fastq(2000, n=5)}},
                                total_bases=10000, file_bases=10000, methods=["prefetch", "aws-http", "ena-ftp"])
        self.assertEqual((row["download_status"], row["download_method"]), ("ok", "aws-http"))
        self.assertEqual(fake.tried, ["prefetch", "aws-http"])

    def test_every_method_fails(self):
        _, row, fake = download(self, {}, total_bases=10000)
        self.assertEqual((row["download_status"], row["download_method"]), ("failed", ""))
        self.assertEqual(fake.tried, ["aws-http", "prefetch", "ena-ftp"])


if __name__ == "__main__":
    unittest.main()
