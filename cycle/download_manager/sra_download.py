"""Download SRA runs using kingfisher (multi-source with automatic fallback)."""

import gzip
import logging
import re
import subprocess
import shutil
from pathlib import Path
from typing import Optional

import pandas as pd

from .config import (
    DEFAULT_DOWNLOAD_DIR,
    DEFAULT_DOWNLOAD_METHODS,
    DEFAULT_OUTPUT_FORMAT,
    DEFAULT_DOWNLOAD_THREADS,
    DEFAULT_EXTRACTION_THREADS,
    FASTQ_DUMP,
    LONG_READ_CHECK,
    MIN_LONG_READ,
    NCBI_METHODS,
    PACBIO_HDF5_SCHEMA,
    SUBREAD_DUMP,
)

logger = logging.getLogger(__name__)


class SRADownloader:
    """Batch download SRA runs to FASTQ using kingfisher."""

    def __init__(
        self,
        output_dir: str = DEFAULT_DOWNLOAD_DIR,
        methods: Optional[list[str]] = None,
        output_format: str = DEFAULT_OUTPUT_FORMAT,
        download_threads: int = DEFAULT_DOWNLOAD_THREADS,
        extraction_threads: int = DEFAULT_EXTRACTION_THREADS,
    ):
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.methods = methods or DEFAULT_DOWNLOAD_METHODS
        self.output_format = output_format
        self.download_threads = download_threads
        self.extraction_threads = extraction_threads

        if not shutil.which("kingfisher"):
            raise RuntimeError("kingfisher not found in PATH. Install kingfisher.")
        self.short_read_runs: set[str] = set()
        self.count_mismatch_runs: set[str] = set()
        self.method_used: dict[str, str] = {}
        # per run: FASTQ bases, the bases its .sra holds for the reads written, the ratio to the
        # metadata's total_bases, and how the FASTQ was written
        self.base_check: dict[str, dict] = {}

    @staticmethod
    def _longest_read(path: Path) -> int:
        """Longest of the first LONG_READ_CHECK reads of a FASTQ."""
        longest = 0
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt") as handle:
            for n, line in enumerate(handle):
                if n % 4 == 1:
                    longest = max(longest, len(line.rstrip("\n")))
                if n >= 4 * LONG_READ_CHECK:
                    break
        return longest

    def _build_cmd(self, accessions: list[str], methods: Optional[list[str]] = None,
                   output_format: Optional[str] = None) -> list[str]:
        """Build the kingfisher get command."""
        cmd = [
            "kingfisher", "get",
            "-r", *accessions,
            "-m", *(methods or self.methods),
            "-f", output_format or self.output_format,
            "--output-directory", str(self.output_dir),
            "--download-threads", str(self.download_threads),
            "-t", str(self.extraction_threads),
            "--hide-download-progress",
        ]
        return cmd

    @staticmethod
    def _count(path: Path) -> Optional[tuple[int, int]]:
        """(reads, bases) of a FASTQ, read once to the end; None when it is cut short or corrupt."""
        opener = gzip.open if path.suffix == ".gz" else open
        reads = bases = 0
        try:
            with opener(path, "rb") as handle:
                for n, line in enumerate(handle):
                    if n % 4 == 1:
                        reads += 1
                        bases += len(line.rstrip(b"\r\n"))
        except (OSError, EOFError):
            return None
        return reads, bases

    def download_one(self, srr: str, expected_bases: Optional[int] = None) -> Optional[Path]:
        """Download a single SRR accession, trying each method in turn.

        A method whose download fails or is cut short is followed by the next one (leftovers of
        the failed attempt are removed first). A short-read run, and a FASTQ whose bases differ
        from its own file's count, are not retried. The method that worked is kept in
        ``method_used``. Returns the path to the output file on success, None on failure (the
        last attempt's files move to ``<srr>.failed/``, where no step looks for reads; the chunk's
        cleanup keeps or deletes them with the run's other files).
        """
        for method in self.methods:
            # a failed attempt's files (FASTQ, .sra, a prefetch folder, an earlier <srr>.failed) go
            # before the next method
            for leftover in [*self.output_dir.glob(f"{srr}[._]*"), self.output_dir / srr]:
                if leftover.is_dir():
                    shutil.rmtree(leftover)
                elif leftover.exists():
                    leftover.unlink()
            result = self._download_with(srr, [method], expected_bases)
            if result is not None:
                self.method_used[srr] = method
                self.count_mismatch_runs.discard(srr)
                return result
            if srr in self.short_read_runs or srr in self.count_mismatch_runs:
                break
            logger.warning(f"{srr}: no usable download by {method}")
        failed = self.output_dir / f"{srr}.failed"
        leftovers = [p for p in [*self.output_dir.glob(f"{srr}[._]*"), self.output_dir / srr] if p.exists() and p != failed]
        if leftovers:
            failed.mkdir(exist_ok=True)
            for leftover in leftovers:
                shutil.move(str(leftover), str(failed / leftover.name))
            logger.warning(f"{srr}: the failed download's files moved to {failed.name}/")
        return None

    def _extract(self, srr: str) -> Optional[tuple[int, str]]:
        """Check the downloaded .sra and write its FASTQ; the .sra is removed after.

        Returns the bases the file holds for the reads written (sra-stat) and how they were
        written, or None when the file is damaged or could not be read or written.
        """
        sra = self.output_dir / f"{srr}.sra"
        try:
            if not sra.exists():
                logger.error(f"{srr}: no .sra file after the download")
                return None
            check = subprocess.run(["vdb-validate", str(sra)], capture_output=True, text=True)
            if check.returncode != 0:
                logger.error(f"{srr}: vdb-validate failed: {check.stderr.strip()[-500:]}")
                return None
            stat = subprocess.run(["sra-stat", "--xml", str(sra)], capture_output=True, text=True)
            run = re.search(r"<Run [^>]*>", stat.stdout)
            if stat.returncode != 0 or run is None:
                logger.error(f"{srr}: sra-stat failed: {stat.stderr.strip()[-500:]}")
                return None
            counts = {key: int(value) for key, value in re.findall(r'(\w+)="(\d+)"', run.group(0))}
            info = subprocess.run(["vdb-dump", "--info", str(sra)], capture_output=True, text=True)
            if PACBIO_HDF5_SCHEMA in info.stdout:
                pending = self.output_dir / f".{srr}.fastq.gz.pending"
                dump = subprocess.run(
                    f"set -o pipefail; {SUBREAD_DUMP} {sra} | pigz -p {self.extraction_threads} > {pending}",
                    shell=True, executable="/bin/bash", capture_output=True, text=True)
                if dump.returncode != 0:
                    logger.error(f"{srr}: subread dump failed: {dump.stderr.strip()[-500:]}")
                    pending.unlink(missing_ok=True)
                    return None
                pending.replace(self.output_dir / f"{srr}.fastq.gz")
                return (counts["base_count_bio"] - counts.get("base_count_bio_bad", 0)
                        - counts.get("base_count_bio_filtered", 0), "pacbio_subreads")
            extract = subprocess.run(
                ["kingfisher", "extract", "--sra", str(sra), "-f", self.output_format,
                 "-t", str(self.extraction_threads), "--output-directory", str(self.output_dir)],
                capture_output=True, text=True)
            if extract.returncode == 0:
                return counts["base_count_bio"], "fasterq_dump"
            logger.error(f"{srr}: extraction failed: {extract.stderr.strip()[-500:]}")
            # fastq-dump next (config.FASTQ_DUMP), compressed as kingfisher does; first the failed
            # attempt's files go
            for partial in [*self.output_dir.glob(f"{srr}*.fastq*"), *self.output_dir.glob("fasterq.tmp.*")]:
                if partial.is_dir():
                    shutil.rmtree(partial)
                else:
                    partial.unlink()
            dump = subprocess.run([*FASTQ_DUMP.split(), str(sra)], cwd=self.output_dir, capture_output=True, text=True)
            written = sorted(self.output_dir.glob(f"{srr}*.fastq"))
            if dump.returncode != 0 or not written:
                logger.error(f"{srr}: fastq-dump failed too: {dump.stderr.strip()[-500:]}")
                for path in written:
                    path.unlink()
                return None
            for path in written:
                pending = self.output_dir / f".{path.name}.gz.pending"
                packed = subprocess.run(f"pigz -c -p {self.extraction_threads} {path} > {pending}",
                                        shell=True, executable="/bin/bash", capture_output=True, text=True)
                if packed.returncode != 0:
                    logger.error(f"{srr}: pigz failed: {packed.stderr.strip()[-500:]}")
                    pending.unlink(missing_ok=True)
                    return None
                pending.replace(self.output_dir / f"{path.name}.gz")
                path.unlink()
            logger.info(f"{srr}: fasterq-dump failed; FASTQ written by fastq-dump")
            return counts["base_count_bio"], "fastq_dump"
        finally:
            sra.unlink(missing_ok=True)

    def _download_with(self, srr: str, methods: list[str], expected_bases: Optional[int]) -> Optional[Path]:
        """One kingfisher attempt with the given methods, checked; None when it gave no usable download."""
        ncbi = methods[0] in NCBI_METHODS
        cmd = self._build_cmd([srr], methods, "sra" if ncbi else None)
        logger.info(f"Downloading {srr}: {' '.join(cmd)}")

        ret = subprocess.run(cmd, capture_output=True, text=True)

        if ret.returncode != 0:
            logger.error(f"kingfisher failed for {srr}: {ret.stderr.strip()}")
            return None

        # aria2 can leave its control file beside a finished download; the gzip test below
        # decides whether the download itself is whole
        for control in self.output_dir.glob(f"{srr}*.aria2"):
            control.unlink()

        file_bases, written = None, "ena_fastq"
        if ncbi:
            extracted = self._extract(srr)
            if extracted is None:
                return None
            file_bases, written = extracted

        # Find output file(s)
        ext = self.output_format.replace(".", "*.")
        matches = sorted(self.output_dir.glob(f"{srr}*.{ext}"))
        if not matches:
            # Try broader match
            matches = sorted(self.output_dir.glob(f"{srr}*"))
            matches = [m for m in matches if m.is_file()]

        if matches:
            logger.info(f"  -> {[f.name for f in matches]}")
            # Each file is read to the end once. Its bases must equal what the .sra holds for the
            # reads written (sra-stat), or for an ENA FASTQ, which has no such count, the metadata's
            # total_bases. A file that fails moves aside with the run's other files (download_one),
            # and download_status.tsv marks the run.
            reads = bases = 0
            for path in matches:
                counts = self._count(path)
                if counts is None:
                    logger.error(f"Truncated or corrupt download for {srr}: {path.name}")
                    return None
                reads, bases = reads + counts[0], bases + counts[1]
            ratio = f"{bases / expected_bases:.4f}" if expected_bases else ""
            self.base_check[srr] = {"fastq_bases": bases, "file_bases": file_bases if ncbi else "",
                                    "bases_to_metadata": ratio, "fastq_written": written}
            logger.info(f"  {srr}: {reads} reads, {bases} bases ({written}); file holds {file_bases}; "
                        f"to metadata total_bases {ratio or 'unknown'}")
            wanted = file_bases if ncbi else expected_bases
            if wanted is not None and bases != wanted:
                logger.error(f"{srr}: {bases} bases written, {'the .sra holds' if ncbi else 'metadata says'} {wanted}")
                self.count_mismatch_runs.add(srr)
                return None
            # A short-read run (in one file or as _1/_2 mates) is refused; long reads split over
            # _1 and _2 are joined into one single-end file
            short = [path.name for path in matches if self._longest_read(path) < MIN_LONG_READ]
            if short:
                logger.error(f"{srr}: no read of {MIN_LONG_READ} bp or more in {short}: short reads, not used")
                self.short_read_runs.add(srr)
                return None
            mates = [self.output_dir / f"{srr}_{mate}.fastq.gz" for mate in (1, 2)]
            if all(mate in matches for mate in mates):
                joined = self.output_dir / f"{srr}.fastq.gz"
                pending = self.output_dir / f".{srr}.fastq.gz.pending"
                with open(pending, "wb") as out:
                    for mate in mates:
                        with open(mate, "rb") as handle:
                            shutil.copyfileobj(handle, out)  # concatenated gzip members are one gzip file
                pending.replace(joined)
                for mate in mates:
                    mate.unlink()
                logger.info(f"  -> joined {[m.name for m in mates]} into {joined.name} as single-end reads")
                return joined
            return matches[0]

        logger.warning(f"No output files found for {srr}")
        return None

    def download_batch(
        self,
        metadata: pd.DataFrame,
        accession_col: str = "srr_accession",
        limit: int = 0,
        batch_size: int = 1,
    ) -> pd.DataFrame:
        """Download runs listed in a metadata DataFrame.

        Args:
            metadata: DataFrame with at least an accession column.
            accession_col: Column name containing SRR accessions.
            limit: Max number of runs to download (0 = all).
            batch_size: Number of accessions per kingfisher call.
                        Use 1 for per-run tracking, or higher for throughput.

        Returns:
            Copy of metadata with added 'fastq_path' and 'download_status' columns.
        """
        df = metadata.copy()
        if limit > 0:
            df = df.head(limit)

        paths = []
        statuses = []

        accessions = list(df[accession_col])
        expected = dict(zip(accessions, df["total_bases"])) if "total_bases" in df else {}

        for i in range(0, len(accessions), batch_size):
            batch = accessions[i : i + batch_size]
            logger.info(
                f"[{i + 1}–{i + len(batch)}/{len(accessions)}] "
                f"Downloading {batch}"
            )

            if batch_size == 1:
                bases = expected.get(batch[0])
                result = self.download_one(batch[0], int(bases) if pd.notna(bases) and bases else None)
                paths.append(str(result) if result else "")
                statuses.append("ok" if result else "short_reads" if batch[0] in self.short_read_runs
                                else "count_mismatch" if batch[0] in self.count_mismatch_runs else "failed")
            else:
                # Batch call — kingfisher handles multiple accessions
                cmd = self._build_cmd(batch)
                ret = subprocess.run(cmd, capture_output=True, text=True)
                for srr in batch:
                    for control in self.output_dir.glob(f"{srr}*.aria2"):
                        control.unlink()
                    matches = sorted(self.output_dir.glob(f"{srr}*"))
                    matches = [m for m in matches if m.is_file()]
                    if ret.returncode == 0 and matches:
                        paths.append(str(matches[0]))
                        statuses.append("ok")
                    else:
                        paths.append("")
                        statuses.append("failed")

        df["fastq_path"] = paths
        df["download_status"] = statuses
        df["download_method"] = [self.method_used.get(a, "") for a in accessions]
        for column in ("fastq_written", "fastq_bases", "file_bases", "bases_to_metadata"):
            df[column] = [self.base_check.get(a, {}).get(column, "") for a in accessions]

        ok = sum(1 for s in statuses if s == "ok")
        logger.info(f"Download complete: {ok}/{len(df)} succeeded")
        return df

    def download_from_list(
        self,
        accession_file: Path,
    ) -> subprocess.CompletedProcess:
        """Download all accessions listed in a text file (one per line).

        This uses kingfisher's native --run-identifiers-list for maximum
        efficiency on large batches.
        """
        cmd = [
            "kingfisher", "get",
            "--run-identifiers-list", str(accession_file),
            "-m", *self.methods,
            "-f", self.output_format,
            "--output-directory", str(self.output_dir),
            "--download-threads", str(self.download_threads),
            "-t", str(self.extraction_threads),
        ]
        logger.info(f"Batch download from {accession_file}: {' '.join(cmd)}")
        return subprocess.run(cmd, text=True)
