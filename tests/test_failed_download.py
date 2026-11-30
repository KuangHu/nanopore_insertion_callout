"""A failed download's files move to <run>.failed/, where no step looks for reads, and the index
stage never reads a run whose download failed (stage 1: a truncated ENA FASTQ of SRR14871142 stopped
the index stage of its chunk with EOFError)."""

import gzip
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import pandas as pd

from cycle.download_manager.sra_download import SRADownloader
from cycle.utils import find_fastq
from test_download_reads import FakeTools, download, fastq

ROOT = Path(__file__).resolve().parents[1]


class TestFailedDownloadFiles(unittest.TestCase):
    def test_a_truncated_ena_fastq_moves_aside(self):
        whole = fastq(2000, n=50)
        out, row, fake = download(self, {"ena-ftp": {"SRR1_subreads.fastq.gz": whole[:len(whole) // 2]}})
        self.assertEqual(fake.tried, ["aws-http", "prefetch", "ena-ftp"])
        self.assertEqual((row["download_status"], row["fastq_path"]), ("failed", ""))
        self.assertEqual(sorted(p.name for p in out.iterdir()), ["SRR1.failed"])
        self.assertEqual(sorted(p.name for p in (out / "SRR1.failed").iterdir()), ["SRR1_subreads.fastq.gz"])
        self.assertIsNone(find_fastq(out, "SRR1"))

    def test_a_count_mismatch_moves_aside(self):
        out, row, _ = download(self, {"aws-http": {"SRR1.fastq.gz": fastq(2000, n=5)}}, file_bases=12000)
        self.assertEqual(row["download_status"], "count_mismatch")
        self.assertEqual(sorted(p.name for p in out.iterdir()), ["SRR1.failed"])
        self.assertIsNone(find_fastq(out, "SRR1"))

    def test_a_new_download_clears_an_earlier_failed_folder(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "SRR1.failed").mkdir()
            (out / "SRR1.failed" / "SRR1.fastq.gz").write_bytes(b"old")
            fake = FakeTools(out, {"aws-http": {"SRR1.fastq.gz": fastq(2000, n=5)}})
            with patch("shutil.which", return_value="/fake/kingfisher"):
                downloader = SRADownloader(output_dir=str(out))
            with patch("cycle.download_manager.sra_download.subprocess.run", side_effect=fake):
                self.assertEqual(downloader.download_one("SRR1"), out / "SRR1.fastq.gz")
            self.assertEqual(sorted(p.name for p in out.iterdir()), ["SRR1.fastq.gz"])


class TestIndexStage(unittest.TestCase):
    def test_a_failed_run_is_not_read(self):
        spec = importlib.util.spec_from_file_location("run_pipeline", ROOT / "scripts" / "run_pipeline.py")
        pipeline = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(pipeline)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rows = [{"srr_accession": s, "organism": "A", "platform": "PACBIO_SMRT"} for s in ("SRRGOOD", "SRRBAD")]
            pd.DataFrame(rows).to_csv(root / "batch.tsv", sep="\t", index=False)
            fq = root / "fastq"
            fq.mkdir()
            (fq / "SRRGOOD.fastq.gz").write_bytes(fastq(2000, n=5))
            whole = fastq(2000, n=50)
            (fq / "SRRBAD.fastq.gz").write_bytes(whole[:len(whole) // 2])  # a truncated file left in place
            pd.DataFrame([{"srr_accession": "SRRGOOD", "download_status": "ok"},
                          {"srr_accession": "SRRBAD", "download_status": "failed"}]).to_csv(
                fq / "download_status.tsv", sep="\t", index=False)
            fasta = root / "ref" / "GCF_1" / "GCF_1_genomic.fna"
            fasta.parent.mkdir(parents=True)
            fasta.write_text(">chr\nACGT\n")
            pd.DataFrame([{"organism": "A", "accession": "GCF_1", "fasta": str(fasta)}]).to_csv(
                root / "ref" / "resolve_status.tsv", sep="\t", index=False)
            aligner = MagicMock()
            argv = ["run_pipeline.py", "--metadata", str(root / "batch.tsv"), "--fastq-dir", str(fq),
                    "--ref-dir", str(root / "ref"), "--align-dir", str(root / "aln"), "--steps", "index"]
            with patch.object(sys, "argv", argv), patch.object(pipeline, "Aligner", return_value=aligner):
                pipeline.main()  # raised EOFError on SRRBAD's file before the fix
            self.assertEqual(aligner.index.call_count, 1)
            # SRRGOOD's file was read: its flat qualities make it CLR
            self.assertEqual(aligner.index.call_args.args, (fasta, "map-pb"))


if __name__ == "__main__":
    unittest.main()
