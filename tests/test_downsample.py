"""Downsampling at the download (user 2026-12-08: runs above 50 Gb cut to 20 Gb by random read sampling with a fixed
seed): the sampler, the download paths, the provenance columns, the record flag and the disk estimate."""

import gzip
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pandas as pd

from cycle.download_manager.config import DOWNSAMPLE_SEED, DOWNSAMPLE_TIME_CAP
from cycle.download_manager.sra_download import SAMPLER, SRADownloader
from test_download_reads import FakeTools

ROOT = Path(__file__).resolve().parents[1]
REAL_RUN = subprocess.run


def reads(n=100, length=1000):
    """n reads of ``length`` bp with distinct names and sequences."""
    return "".join(f"@r{i} n={i}\n{'ACGT'[i % 4] * length}\n+\n{'I' * length}\n" for i in range(n)).encode()


def load(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class StreamTools(FakeTools):
    """FakeTools, and the sampling pipelines run for real with the .sra stream replaced by the run's FASTQ
    (``cat``); fasterq_ok=False: the fasterq-dump stream fails. ``timeouts``: the time limit of each command."""

    def __init__(self, out, by_method, fasterq_ok=True, **kwargs):
        super().__init__(out, by_method, **kwargs)
        self.fasterq_ok, self.timeouts, self.streams = fasterq_ok, [], []

    def __call__(self, cmd, **kwargs):
        self.timeouts.append(kwargs.get("timeout"))
        if isinstance(cmd, str) and str(SAMPLER) in cmd:
            self.calls.append(cmd)
            source = cmd.split("set -o pipefail; ", 1)[1].split(" | ", 1)[0]
            self.streams.append(source.split()[0])
            if source.startswith("pigz -dc"):  # an ENA FASTQ
                return REAL_RUN(cmd, **kwargs)
            if source.startswith("fasterq-dump") and not self.fasterq_ok:
                return subprocess.CompletedProcess(cmd, 3, "", "fasterq-dump quit with error code 3")
            whole = Path(kwargs["cwd"]) / ".stream.fastq"
            whole.write_bytes(b"".join(gzip.decompress(data) for data in self.files.values()))
            try:
                return REAL_RUN(cmd.replace(source, f"cat {whole}"), **kwargs)
            finally:
                whole.unlink()
        return super().__call__(cmd, **kwargs)


def download(test, by_method, total_bases=100_000, **columns):
    """download_batch over run SRR1 (100 reads of 1000 bp unless by_method says otherwise); columns are added to its
    metadata row. StreamTools options go in columns under the key "tools"."""
    tmp = tempfile.TemporaryDirectory()
    test.addCleanup(tmp.cleanup)
    out = Path(tmp.name)
    fake = StreamTools(out, by_method, **columns.pop("tools", {}))
    with patch("shutil.which", return_value="/fake/kingfisher"):
        downloader = SRADownloader(output_dir=str(out))
    with patch("cycle.download_manager.sra_download.subprocess.run", side_effect=fake):
        table = downloader.download_batch(pd.DataFrame({"srr_accession": ["SRR1"], "total_bases": [total_bases],
                                                        **{k: [v] for k, v in columns.items()}}))
    return out, table.iloc[0], fake, downloader


def fastq_reads(path):
    with gzip.open(path, "rt") as handle:
        return handle.read().splitlines()[0::4]


WHOLE = {"SRR1.fastq.gz": gzip.compress(reads())}


class TestSampler(unittest.TestCase):
    def sample(self, data, fraction, seed):
        with tempfile.TemporaryDirectory() as tmp:
            counts = Path(tmp) / "counts.json"
            result = subprocess.run([sys.executable, str(SAMPLER), "--fraction", str(fraction), "--seed", str(seed),
                                     "--counts", str(counts)], input=data, capture_output=True)
            return result.returncode, result.stdout, json.loads(counts.read_text()) if counts.exists() else None

    def test_the_same_seed_keeps_the_same_reads(self):
        a, b = self.sample(reads(), 0.3, 7), self.sample(reads(), 0.3, 7)
        self.assertEqual(a, b)
        self.assertNotEqual(a[1], self.sample(reads(), 0.3, 8)[1])

    def test_kept_reads_are_whole_records_in_order_and_counted(self):
        rc, out, counts = self.sample(reads(), 0.3, 7)
        kept = out.decode().splitlines()
        self.assertEqual(rc, 0)
        self.assertEqual(len(kept) % 4, 0)
        names = kept[0::4]
        self.assertEqual(names, sorted(names, key=lambda n: int(n.split("=")[1])))
        self.assertTrue(set(out.decode().split("@")[1:]) <= set(reads().decode().split("@")[1:]))
        self.assertEqual(counts, {"reads_before": 100, "bases_before": 100_000, "reads_after": len(names),
                                  "bases_after": 1000 * len(names)})
        self.assertTrue(10 < len(names) < 50)

    def test_a_record_cut_short_fails(self):
        rc, _, counts = self.sample(b"\n".join(reads().split(b"\n")[:-3]) + b"\n", 0.3, 7)  # the last read without + and qualities
        self.assertNotEqual(rc, 0)
        self.assertIsNone(counts)


class TestDownsampledDownload(unittest.TestCase):
    def test_an_sra_above_its_target_is_streamed_into_the_sampler(self):
        out, row, fake, d = download(self, {"aws-http": WHOLE}, downsample_bases=30_000, downsample_seed=7)
        self.assertEqual((row["download_status"], row["download_method"], row["fastq_written"]),
                         ("ok", "aws-http", "fasterq_dump_sampled"))
        self.assertEqual(fake.streams, ["fasterq-dump"])
        self.assertNotIn(["kingfisher", "extract"], [c[:2] for c in fake.calls if isinstance(c, list)])
        kept = fastq_reads(out / "SRR1.fastq.gz")
        self.assertEqual((row["downsample_fraction"], row["downsample_seed"]), (0.3, 7))
        self.assertEqual((row["downsample_reads_before"], row["downsample_bases_before"]), (100, 100_000))
        self.assertEqual((row["downsample_reads_after"], row["downsample_bases_after"]), (len(kept), 1000 * len(kept)))
        self.assertEqual((row["fastq_bases"], row["file_bases"], row["bases_to_metadata"]), (1000 * len(kept), 100_000, "1.0000"))
        self.assertEqual(d.downsampled["SRR1"]["file_bytes"], 3)  # the fake .sra
        self.assertEqual(sorted(p.name for p in out.iterdir()), ["SRR1.fastq.gz"])

    def test_the_same_seed_gives_the_same_reads_and_the_default_seed_is_used(self):
        a = fastq_reads(download(self, {"aws-http": WHOLE}, downsample_bases=30_000, downsample_seed=7)[0] / "SRR1.fastq.gz")
        b = fastq_reads(download(self, {"aws-http": WHOLE}, downsample_bases=30_000, downsample_seed=7)[0] / "SRR1.fastq.gz")
        self.assertEqual(a, b)
        for seed in ({}, {"downsample_seed": ""}, {"downsample_seed": float("nan")}):
            out, row, _, _ = download(self, {"aws-http": WHOLE}, downsample_bases=30_000, **seed)
            self.assertEqual(row["downsample_seed"], DOWNSAMPLE_SEED, seed)
        self.assertNotEqual(a, fastq_reads(out / "SRR1.fastq.gz"))

    def test_a_run_not_above_its_target_is_not_sampled(self):
        for target in (100_000, 200_000, ""):
            out, row, fake, d = download(self, {"aws-http": WHOLE}, downsample_bases=target)
            self.assertEqual((row["download_status"], row["fastq_written"], row["fastq_bases"]), ("ok", "fasterq_dump", 100_000))
            self.assertEqual((row["downsample_fraction"], fake.streams, d.downsampled), ("", [], {}))

    def test_without_the_columns_nothing_changes(self):
        out, row, fake, d = download(self, {"aws-http": WHOLE})
        self.assertFalse([c for c in row.index if c.startswith("downsample")])
        self.assertEqual((row["fastq_written"], fake.streams), ("fasterq_dump", []))

    def test_fastq_dump_streams_when_fasterq_dump_fails(self):
        out, row, fake, _ = download(self, {"aws-http": WHOLE}, downsample_bases=30_000, tools={"fasterq_ok": False})
        self.assertEqual((row["download_status"], row["fastq_written"]), ("ok", "fastq_dump_sampled"))
        self.assertEqual(fake.streams, ["fasterq-dump", "fastq-dump"])
        self.assertEqual(sorted(p.name for p in out.iterdir()), ["SRR1.fastq.gz"])

    def test_a_pacbio_rs_file_streams_its_subreads(self):
        out, row, fake, _ = download(self, {"aws-http": WHOLE}, downsample_bases=30_000,
                                     tools={"schema": "NCBI:SRA:PacBio:smrt:db"})
        self.assertEqual((row["download_status"], row["fastq_written"]), ("ok", "pacbio_subreads_sampled"))
        self.assertEqual(fake.streams, ["fastq-dump"])

    def test_a_stream_differing_from_the_file_is_a_count_mismatch(self):
        out, row, fake, _ = download(self, {"aws-http": WHOLE, "prefetch": WHOLE}, downsample_bases=30_000,
                                     tools={"file_bases": 120_000})
        self.assertEqual(row["download_status"], "count_mismatch")
        self.assertEqual(fake.tried, ["aws-http"])
        self.assertFalse(list(out.glob("SRR1.fastq.gz")))
        self.assertEqual(row["downsample_fraction"], "")

    def test_an_ena_fastq_is_checked_whole_then_sampled(self):
        out, row, fake, _ = download(self, {"ena-ftp": {"SRR1_1.fastq.gz": gzip.compress(reads(50)),
                                                        "SRR1_2.fastq.gz": gzip.compress(reads(50))}},
                                     downsample_bases=30_000, download_methods="ena-ftp")
        self.assertEqual((row["download_status"], row["download_method"], row["fastq_written"]),
                         ("ok", "ena-ftp", "ena_fastq_sampled"))
        self.assertEqual(fake.streams, ["pigz"])
        self.assertEqual((row["downsample_reads_before"], row["downsample_bases_before"]), (100, 100_000))
        self.assertEqual(row["fastq_bases"], row["downsample_bases_after"])
        self.assertEqual(sorted(p.name for p in out.iterdir()), ["SRR1.fastq.gz"])

    def test_the_time_limits_of_a_downsampled_run_are_capped(self):
        big = {"aws-http": WHOLE}
        _, _, fake, _ = download(self, big, total_bases=1e12, downsample_bases=30_000)
        self.assertLessEqual(max(t for t in fake.timeouts if t), DOWNSAMPLE_TIME_CAP)
        _, _, fake, _ = download(self, big, total_bases=1e12)
        self.assertGreater(max(t for t in fake.timeouts if t), DOWNSAMPLE_TIME_CAP)  # 30 min per Gb: 500,000 s


class TestRecordFlag(unittest.TestCase):
    def test_records_of_a_downsampled_run_are_flagged_and_others_left_alone(self):
        rp = load(ROOT / "scripts" / "run_pipeline.py")
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            (t / "fq").mkdir()
            pd.DataFrame({"srr_accession": ["SRR1", "SRR2"], "download_status": ["ok", "ok"], "downsample_bases": [30_000, ""],
                          "downsample_fraction": [0.3, ""], "downsample_seed": [7, ""], "downsample_reads_before": [100, ""],
                          "downsample_bases_before": [100_000, ""], "downsample_reads_after": [31, ""],
                          "downsample_bases_after": [31_000, ""]}).to_csv(t / "fq" / "download_status.tsv", sep="\t", index=False)
            texts = {}
            for sid in ("SRR1", "SRR2"):
                (t / "fmt" / sid).mkdir(parents=True)
                path = t / "fmt" / sid / f"{sid}_is_records.json"
                path.write_text(json.dumps([{"is_id": "a", "sample_id": sid}, {"is_id": "b", "sample_id": sid}], indent=2))
                texts[sid] = path.read_text()
            rp.flag_downsampled(t / "fq", t / "fmt")
            flagged = json.loads((t / "fmt" / "SRR1" / "SRR1_is_records.json").read_text())
            self.assertEqual((t / "fmt" / "SRR2" / "SRR2_is_records.json").read_text(), texts["SRR2"])
        self.assertEqual(len(flagged), 2)
        for record in flagged:
            flag = record["downsampled"]
            self.assertEqual({k: flag[k] for k in ("fraction", "seed", "reads_before", "bases_before", "reads_after", "bases_after")},
                             {"fraction": 0.3, "seed": 7, "reads_before": 100, "bases_before": 100_000, "reads_after": 31,
                              "bases_after": 31_000})
            self.assertIn("subsample", flag["note"])

    def test_no_downsample_columns_change_nothing(self):
        rp = load(ROOT / "scripts" / "run_pipeline.py")
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp)
            (t / "fq").mkdir()
            (t / "fmt" / "SRR1").mkdir(parents=True)
            pd.DataFrame({"srr_accession": ["SRR1"], "download_status": ["ok"]}).to_csv(t / "fq" / "download_status.tsv", sep="\t", index=False)
            path = t / "fmt" / "SRR1" / "SRR1_is_records.json"
            path.write_text('[{"is_id": "a"}]')
            rp.flag_downsampled(t / "fq", t / "fmt")
            self.assertEqual(path.read_text(), '[{"is_id": "a"}]')


class TestDiskEstimate(unittest.TestCase):
    def estimate(self, rows):
        db = load(ROOT / "scripts" / "disk_budget.py")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "s.tsv"
            pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
            with patch("builtins.print") as printed:
                db.estimate(SimpleNamespace(samples=str(path), scale=1.0))
            return printed.call_args[0][0], db

    def test_a_downsampled_run_reserves_its_file_and_the_target(self):
        need, db = self.estimate([{"srr_accession": "A", "platform": "PACBIO_SMRT", "instrument": "Revio",
                                   "total_bases": 400e9, "downsample_bases": 20e9}])
        self.assertEqual(need, round(db.CHUNK_FIXED + db.DOWNSAMPLE_FILE_BYTES_PER_BASE * 400e9 + 3.6 * 20e9))

    def test_a_run_below_its_target_or_without_one_is_as_before(self):
        for extra in ({"downsample_bases": 20e9}, {"downsample_bases": ""}, {}):
            need, db = self.estimate([{"srr_accession": "A", "platform": "OXFORD_NANOPORE", "instrument": "MinION",
                                       "total_bases": 10e9, **extra}])
            self.assertEqual(need, round(db.CHUNK_FIXED + 4.6 * 10e9), extra)

    def test_after_the_download_the_subsample_counts(self):
        need, db = self.estimate([{"srr_accession": "A", "platform": "OXFORD_NANOPORE", "instrument": "MinION",
                                   "total_bases": 400e9, "fastq_bases": 19.9e9, "downsample_bases": 20e9}])
        self.assertEqual(need, round(db.CHUNK_FIXED + 4.6 * 19.9e9))


if __name__ == "__main__":
    unittest.main()
