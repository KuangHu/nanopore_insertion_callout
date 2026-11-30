"""Extract IS elements with flanking regions via targeted local assembly.

After circle detection, reads mapped to IS bait sequences are extracted,
assembled per IS element with miniasm + minipolish, and the IS consensus is
located within the assembled contig to extract upstream/downstream flanks.

Output: JSON (ISExtractor-compatible) and TSV per sample.
"""

import csv
import hashlib
import json
import logging
import math
import os
import re
import shutil
import subprocess
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Optional

import pysam

from ..preprocess.config import DEFAULT_MINIMAP2_PRESET

from .config import (
    DEFAULT_ASSEMBLY_TIMEOUT,
    DEFAULT_FLANK_SIZE,
    DEFAULT_FORMATTER_OUTPUT_DIR,
    DEFAULT_MIN_ENTROPY,
    DEFAULT_MIN_READS_FOR_ASSEMBLY,
    COPY_MIN_COVERAGE,
    COPY_MIN_IDENTITY,
    LOCAL_COPY_MIN_COVERAGE,
    LOCAL_COPY_WINDOW,
    MAX_ELEMENT_READS,
    MAX_END_CLIP,
    MAX_FALLBACK_READS,
    MAX_OVERHANG,
    POLISH_PAD,
    POLISH_ROUNDS,
    RAW_READ_METHOD,
)

logger = logging.getLogger(__name__)
csv.field_size_limit(100_000_000)  # consensus and read-name fields are long
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


class ISFormatter:
    """Extract IS elements + flanking regions from circle detection BAMs.

    For each IS element with mapped reads, performs targeted local assembly
    (miniasm + minipolish) and extracts flanking sequences from the assembled
    contig.  Falls back to the longest read when assembly fails.
    """

    def __init__(
        self,
        output_dir: str = DEFAULT_FORMATTER_OUTPUT_DIR,
        flank_size: int = DEFAULT_FLANK_SIZE,
        min_reads: int = DEFAULT_MIN_READS_FOR_ASSEMBLY,
        assembly_timeout: int = DEFAULT_ASSEMBLY_TIMEOUT,
        min_entropy: float = DEFAULT_MIN_ENTROPY,
        require_th_reads: bool = False,
        threads: int = 4,
    ):
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.flank_size = flank_size
        self.require_th_reads = require_th_reads
        self.min_reads = min_reads
        self.assembly_timeout = assembly_timeout
        self.min_entropy = min_entropy
        self.threads = threads

        for tool in ("minimap2", "miniasm"):
            if not shutil.which(tool):
                raise RuntimeError(f"{tool} not found in PATH")

        # minipolish is optional — we fall back to unpolished contigs
        self._have_minipolish = shutil.which("minipolish") is not None
        if not self._have_minipolish:
            logger.warning(
                "minipolish not found in PATH; will use unpolished contigs"
            )

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _seq_entropy(seq: str) -> float:
        """Shannon entropy in bits per base (0 = homopolymer, 2 = random)."""
        if not seq:
            return 0.0
        seq = seq.upper()
        n = len(seq)
        counts = Counter(seq)
        return -sum((c / n) * math.log2(c / n) for c in counts.values())

    def _load_circle_summary(self, summary_tsv: Path) -> list[dict]:
        """Load circle summary TSV and return IS entries with good consensus.

        Filters out entries with no mapped reads or low-complexity consensus
        (entropy below ``min_entropy``).  When ``require_th_reads`` is True,
        also skips entries with zero tail-head junction reads.
        """
        entries: list[dict] = []
        skipped_no_reads = 0
        skipped_low_complexity = 0
        skipped_no_th = 0

        with open(summary_tsv) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                n_total = int(row.get("n_total_mapped", 0))
                if n_total == 0:
                    skipped_no_reads += 1
                    if self.require_th_reads:
                        continue

                consensus = row.get("consensus", "")
                if not consensus or self._seq_entropy(consensus) < self.min_entropy:
                    skipped_low_complexity += 1
                    continue

                n_th = int(row.get("n_tail_head_reads", 0))
                if self.require_th_reads and n_th == 0:
                    skipped_no_th += 1
                    continue

                entries.append({
                    "is_uuid": row["is_uuid"],
                    "chrom": row["chrom"],
                    "start": int(row["start"]),
                    "end": int(row["end"]),
                    "family": row.get("family", "NA"),
                    "subfamily": row.get("subfamily", "NA"),
                    "consensus_length": int(row.get("consensus_length", 0)),
                    "consensus": consensus,
                    "n_tail_head_reads": n_th,
                    "n_tail_head_clipped_reads": int(row.get("n_tail_head_clipped_reads") or 0),
                    "n_multipass_circle_reads": int(row.get("n_multipass_circle_reads") or 0),
                    "multipass_read_ids": [r for r in (row.get("multipass_read_ids") or "").split(",") if r],
                    "n_genome_head_reads": int(row.get("n_genome_head_reads", 0)),
                    "n_tail_genome_reads": int(row.get("n_tail_genome_reads", 0)),
                    "n_total_mapped": n_total,
                    "example_th_read": row.get("example_th_read", ""),
                    "example_th_read_id": row.get("example_th_read_id", ""),
                    "junction_seq": row.get("junction_seq", ""),
                    "tail_head_read_ids": [r for r in row.get("tail_head_read_ids", "").split(",") if r],
                    "target_duplication": row.get("target_duplication", ""),
                    "support_read_ids": [r for r in (row.get("support_read_ids") or "").split(",") if r],
                })

        total_rows = (
            len(entries) + skipped_no_reads
            + skipped_low_complexity + skipped_no_th
        )
        skip_parts = [
            f"{skipped_no_reads} no-reads",
            f"{skipped_low_complexity} low-complexity",
        ]
        if skipped_no_th:
            skip_parts.append(f"{skipped_no_th} no-TH-junction")
        logger.info(
            f"Loaded {len(entries)}/{total_rows} IS elements from "
            f"{summary_tsv.name} (skipped {', '.join(skip_parts)})"
        )
        return entries

    def _extract_all_reads(
        self, bam_paths: list[Path], uuids: set[str], wanted_names: set[str],
    ) -> tuple[dict[str, list[tuple[str, str, str]]], dict[str, set[str]], dict[str, tuple[str, str, str]]]:
        """Scan all BAMs once and group reads by IS UUID.

        Each BAM is read in a single pass.  Reads are assigned to a UUID
        by parsing the bait reference name (``{uuid}__...``).  Reads are
        deduplicated by (uuid, read_name).

        Returns three dicts: uuid -> list of (read_id, sequence, qual_str);
        uuid -> names of its reads mapped with MAPQ above 0, the ones the
        mapper could tell apart from other baits; and read name -> read for
        the names in ``wanted_names``, whichever bait they mapped to.
        """
        reads_by_uuid: dict[str, list[tuple[str, str, str]]] = {
            u: [] for u in uuids
        }
        seen: dict[str, set[str]] = {u: set() for u in uuids}
        confident: dict[str, set[str]] = {u: set() for u in uuids}
        by_name: dict[str, tuple[str, str, str]] = {}

        for bam_path in bam_paths:
            try:
                bam = pysam.AlignmentFile(str(bam_path), "rb")
            except Exception as exc:
                logger.warning(f"Cannot open BAM {bam_path}: {exc}")
                continue

            for read in bam.fetch():
                if read.is_unmapped or read.is_secondary or read.is_supplementary:
                    continue

                ref_name = read.reference_name or ""
                # Bait headers: {uuid}__{type}__...
                sep = ref_name.find("__")
                if sep == -1:
                    continue
                uuid = ref_name[:sep]
                name = read.query_name
                if uuid not in uuids and name not in wanted_names:
                    continue

                seq = read.query_sequence
                if not seq:
                    continue

                qual = read.query_qualities
                if qual is not None:
                    qual_str = "".join(chr(q + 33) for q in qual)
                else:
                    qual_str = "I" * len(seq)  # default Q40

                if name in wanted_names:
                    by_name[name] = (name, seq, qual_str)
                if uuid not in uuids or name in seen[uuid]:
                    continue
                seen[uuid].add(name)
                reads_by_uuid[uuid].append((name, seq, qual_str))
                if read.mapping_quality > 0:
                    confident[uuid].add(name)

            bam.close()

        total = sum(len(v) for v in reads_by_uuid.values())
        logger.info(
            f"Extracted {total} reads across {len(uuids)} IS elements "
            f"from {len(bam_paths)} BAM(s)"
        )
        return reads_by_uuid, confident, by_name

    def _assemble_reads(
        self, fastq_path: Path, work_dir: Path, fallbacks: list[str],
    ) -> Optional[str]:
        """Run minimap2 overlap + miniasm + minipolish assembly pipeline.

        Returns the longest contig sequence, or None on failure. Each failure,
        and an unpolished contig, is added to ``fallbacks``.
        """
        overlaps_paf = work_dir / "overlaps.paf"
        raw_gfa = work_dir / "raw.gfa"
        polished_gfa = work_dir / "polished.gfa"

        # 1. All-vs-all overlap with minimap2
        try:
            result = subprocess.run(
                [
                    "minimap2", "-x", "ava-ont",
                    "-t", str(self.threads),
                    str(fastq_path), str(fastq_path),
                ],
                capture_output=True,
                timeout=self.assembly_timeout,
            )
            if result.returncode != 0:
                logger.debug(
                    f"minimap2 overlap failed: {result.stderr.decode().strip()}"
                )
                fallbacks.append("assembly: minimap2 overlap failed")
                return None
            overlaps_paf.write_bytes(result.stdout)
        except subprocess.TimeoutExpired:
            logger.warning(f"minimap2 overlap timed out for {fastq_path}")
            fallbacks.append(f"assembly: minimap2 overlap timed out after {self.assembly_timeout} s")
            return None
        except Exception as exc:
            logger.debug(f"minimap2 overlap error: {exc}")
            fallbacks.append("assembly: minimap2 overlap error")
            return None

        if overlaps_paf.stat().st_size == 0:
            logger.debug("No overlaps found, skipping assembly")
            fallbacks.append("assembly: no read overlaps")
            return None

        # 2. miniasm — assemble unitigs
        try:
            result = subprocess.run(
                ["miniasm", "-f", str(fastq_path), str(overlaps_paf)],
                capture_output=True,
                timeout=self.assembly_timeout,
            )
            if result.returncode != 0:
                logger.debug(
                    f"miniasm failed: {result.stderr.decode().strip()}"
                )
                fallbacks.append("assembly: miniasm failed")
                return None
            raw_gfa.write_bytes(result.stdout)
        except subprocess.TimeoutExpired:
            logger.warning(f"miniasm timed out for {fastq_path}")
            fallbacks.append(f"assembly: miniasm timed out after {self.assembly_timeout} s")
            return None
        except Exception as exc:
            logger.debug(f"miniasm error: {exc}")
            fallbacks.append("assembly: miniasm error")
            return None

        contig = self._parse_gfa_longest(raw_gfa)
        if contig is None:
            fallbacks.append("assembly: miniasm gave no contig")
            return None

        # 3. minipolish — polish the assembly (optional)
        if self._have_minipolish:
            try:
                result = subprocess.run(
                    [
                        "minipolish",
                        "-t", str(self.threads),
                        str(fastq_path), str(raw_gfa),
                    ],
                    capture_output=True,
                    timeout=self.assembly_timeout * 2,
                )
                if result.returncode == 0:
                    polished_gfa.write_bytes(result.stdout)
                    polished = self._parse_gfa_longest(polished_gfa)
                    if polished is not None:
                        return polished
                    logger.debug(
                        "minipolish produced no contigs, using unpolished"
                    )
                    fallbacks.append("assembly: minipolish gave no contig; unpolished contig used")
                else:
                    logger.debug(
                        f"minipolish failed: {result.stderr.decode().strip()}, "
                        f"using unpolished contig"
                    )
                    fallbacks.append("assembly: minipolish failed; unpolished contig used")
            except subprocess.TimeoutExpired:
                logger.warning(f"minipolish timed out for {fastq_path}, using unpolished contig")
                fallbacks.append(f"assembly: minipolish timed out after {self.assembly_timeout * 2} s; "
                                 "unpolished contig used")
            except Exception as exc:
                logger.debug(f"minipolish error: {exc}, using unpolished")
                fallbacks.append("assembly: minipolish error; unpolished contig used")

        return contig

    def _parse_gfa_longest(self, gfa_path: Path) -> Optional[str]:
        """Parse GFA S-lines and return the longest contig sequence."""
        longest = None
        longest_len = 0

        try:
            with open(gfa_path) as fh:
                for line in fh:
                    if not line.startswith("S\t"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 3:
                        continue
                    seq = parts[2]
                    if seq and len(seq) > longest_len:
                        longest = seq
                        longest_len = len(seq)
        except Exception as exc:
            logger.debug(f"Failed to parse GFA {gfa_path}: {exc}")
            return None

        return longest

    def _locate_is_in_contig(
        self, contig_seq: str, consensus_seq: str, work_dir: Path, fallbacks: list[str],
    ) -> Optional[tuple[int, int, str]]:
        """Map IS consensus to contig via minimap2 and return (start, end, strand).

        Writes temporary FASTA files for the contig and consensus, runs
        minimap2 -a, and parses the SAM output for the best alignment. A timeout
        is added to ``fallbacks``.
        """
        contig_fa = work_dir / "contig.fa"
        consensus_fa = work_dir / "consensus.fa"

        contig_fa.write_text(f">contig\n{contig_seq}\n")
        consensus_fa.write_text(f">consensus\n{consensus_seq}\n")

        try:
            result = subprocess.run(
                [
                    "minimap2", "-a",
                    "--secondary=no",
                    "-t", "1",
                    str(contig_fa), str(consensus_fa),
                ],
                capture_output=True,
                timeout=self.assembly_timeout,
            )
            if result.returncode != 0:
                return None
        except subprocess.TimeoutExpired:
            logger.warning(f"minimap2 timed out locating the element in {contig_fa}")
            fallbacks.append(f"locating the element: minimap2 timed out after {self.assembly_timeout} s")
            return None
        except Exception:
            return None

        # Parse SAM output
        best_start = None
        best_end = None
        best_strand = "+"
        best_mapq = -1

        for line in result.stdout.decode().splitlines():
            if line.startswith("@"):
                continue
            fields = line.split("\t")
            if len(fields) < 11:
                continue

            flag = int(fields[1])
            if flag & (4 | 256 | 2048):  # unmapped, secondary, supplementary
                continue

            mapq = int(fields[4])
            pos = int(fields[3]) - 1  # SAM is 1-based
            cigar = fields[5]

            # A local match cannot define both ends of the full insertion.
            # Require a complete primary query alignment with known mapping
            # confidence. Reject split candidates and clips longer than
            # MAX_END_CLIP rather than exporting a subinterval as the element.
            # A short soft clip is the noisy end of the called consensus: the
            # element is extended over the same number of contig bases.
            operations = re.findall(r"(\d+)([MIDNSHP=X])", cigar)
            if not operations or "".join(n + op for n, op in operations) != cigar:
                continue
            left_clip = int(operations[0][0]) if operations[0][1] == "S" else 0
            right_clip = int(operations[-1][0]) if operations[-1][1] == "S" and len(operations) > 1 else 0
            inner = operations[(1 if left_clip else 0):len(operations) - (1 if right_clip else 0)]
            if mapq == 0 or mapq == 255 or any(op in "SHN" for _, op in inner):
                continue
            if left_clip > MAX_END_CLIP or right_clip > MAX_END_CLIP:
                continue
            query_len = sum(int(n) for n, op in operations if op in "MIS=X")
            if query_len != len(consensus_seq):
                continue
            if inner[0][1] not in "M=X" or inner[-1][1] not in "M=X":
                continue

            # Calculate alignment length from CIGAR
            ref_len = sum(
                int(n) for n, op in re.findall(r"(\d+)([MDNX=])", cigar)
            )
            # SAM gives the CIGAR along the contig, so a left clip lies before pos on either strand
            pos -= left_clip
            ref_len += left_clip + right_clip
            if pos < 0 or ref_len <= 0 or pos + ref_len > len(contig_seq):
                continue

            strand = "-" if (flag & 16) else "+"

            if mapq > best_mapq:
                best_mapq = mapq
                best_start = pos
                best_end = pos + ref_len
                best_strand = strand

        if best_start is None:
            return None

        return (best_start, best_end, best_strand)

    def _extract_flanks_from_contig(
        self,
        contig_seq: str,
        is_start: int,
        is_end: int,
        flank_size: int,
    ) -> tuple[str, str]:
        """Extract upstream and downstream flanks from contig around IS position."""
        up_start = max(0, is_start - flank_size)
        upstream = contig_seq[up_start:is_start]

        down_end = min(len(contig_seq), is_end + flank_size)
        downstream = contig_seq[is_end:down_end]

        return upstream, downstream

    def _element_and_flanks(
        self, contig_seq: str, loc: tuple[int, int, str], flank_size: int,
    ) -> tuple[str, str, str]:
        """Element, upstream and downstream flank, all on the strand of the called consensus.

        The consensus follows the reference, so upstream is the reference side
        before the insertion whichever strand the contig or read came out on.
        """
        is_start, is_end, strand = loc
        element = contig_seq[is_start:is_end]
        upstream, downstream = self._extract_flanks_from_contig(contig_seq, is_start, is_end, flank_size)
        if strand == "-":
            element = element.translate(COMPLEMENT)[::-1]
            upstream, downstream = downstream.translate(COMPLEMENT)[::-1], upstream.translate(COMPLEMENT)[::-1]
        return element, upstream, downstream

    def _fallback_flanks_from_longest_read(
        self,
        reads: list[tuple[str, str, str]],
        consensus_seq: str,
        work_dir: Path,
        flank_size: int,
        fallbacks: list[str],
        preset: str,
    ) -> Optional[tuple[str, str, str, str, str, int]]:
        """Extract IS + flanks from the longest read that holds the whole element.

        Reads are tried longest first, because the longest read may end inside
        the element. A read with both flanks complete is taken at once;
        otherwise the first read in which the element was found is used.
        That read is then polished with the other reads, since a single raw
        read carries its own sequencing errors.

        Returns (is_sequence, upstream, downstream, method, read_id, n_polishing_reads) or
        None; method is "polished_read", or "longest_read" (the raw read) when polishing was
        not possible, read_id names the read the sequence was taken from, and
        n_polishing_reads counts the other reads that polished it (0 for a raw read). Why
        polishing was partial or not possible is added to ``fallbacks``.
        """
        backbone = None
        by_length = sorted(reads, key=lambda read: len(read[1]), reverse=True)
        for read_id, read_seq, _ in by_length[:MAX_FALLBACK_READS]:
            loc = self._locate_is_in_contig(read_seq, consensus_seq, work_dir, fallbacks)
            if loc is None:
                continue
            complete = loc[0] >= flank_size and len(read_seq) - loc[1] >= flank_size
            if backbone is None or complete:
                backbone = (read_seq, loc, read_id)
            if complete:
                break
        if backbone is None:
            fallbacks.append(f"read: the element was found in none of the {min(len(reads), MAX_FALLBACK_READS)} "
                             "longest reads")
            return None

        read_seq, (is_start, is_end, strand), read_id = backbone
        window = read_seq[max(0, is_start - POLISH_PAD):is_end + POLISH_PAD]
        polished, n_polishing = self._polish(window, read_id, reads, work_dir, fallbacks, preset)
        if polished is not None:
            loc = self._locate_is_in_contig(polished, consensus_seq, work_dir, fallbacks)
            if loc is not None:
                return (*self._element_and_flanks(polished, loc, flank_size), "polished_read", read_id, n_polishing)
            fallbacks.append("polishing: element not found in the polished read; raw read used")

        return (*self._element_and_flanks(read_seq, (is_start, is_end, strand), flank_size), RAW_READ_METHOD, read_id, 0)

    def _polish(
        self, backbone: str, backbone_id: str, reads: list[tuple[str, str, str]], work_dir: Path,
        fallbacks: list[str], preset: str,
    ) -> tuple[Optional[str], int]:
        """Polish a backbone sequence with racon, the reads aligned with the sample's minimap2 preset.

        Returns the polished sequence, or None if no round succeeded, and the number of reads
        other than the backbone read that passed the polishing filter in the first round. With
        none, racon would only give the backbone back, so the raw read is used. A round that
        fails ends polishing; it is added to ``fallbacks``.
        """
        if len(reads) < self.min_reads:
            fallbacks.append(f"polishing: {len(reads)} reads, fewer than {self.min_reads}; raw read used")
            return None, 0
        reads_fq = work_dir / "polish_reads.fq"
        with open(reads_fq, "w") as fh:
            for read_id, seq, qual in reads:
                fh.write(f"@{read_id}\n{seq}\n+\n{qual}\n")
        target_fa = work_dir / "backbone.fa"
        overlaps = work_dir / "polish.paf"
        polished, n_polishing = None, 0
        for round_ in range(1, POLISH_ROUNDS + 1):
            target_fa.write_text(f">polish_target\n{polished or backbone}\n")
            kept_from = f"round {round_ - 1} kept" if polished else "raw read used"
            try:
                mapped = subprocess.run(
                    ["minimap2", "-x", preset, "-t", str(self.threads), str(target_fa), str(reads_fq)],
                    capture_output=True, timeout=self.assembly_timeout,
                )
                if mapped.returncode != 0:
                    fallbacks.append(f"polishing: minimap2 failed in round {round_}; {kept_from}")
                    break
                # Keep a read only where it follows the backbone to the end of one of the two:
                # a read from another copy of the element leaves the backbone inside the flank.
                kept = []
                for line in mapped.stdout.decode().splitlines():
                    f = line.split("\t")
                    q_len, q_start, q_end, t_len, t_start, t_end = (int(f[i]) for i in (1, 2, 3, 6, 7, 8))
                    q_left, q_right = (q_start, q_len - q_end) if f[4] == "+" else (q_len - q_end, q_start)
                    if min(q_left, t_start) <= MAX_OVERHANG and min(q_right, t_len - t_end) <= MAX_OVERHANG:
                        kept.append(line)
                overlaps.write_text("\n".join(kept) + "\n")
                if round_ == 1:
                    n_polishing = len({line.split("\t")[0] for line in kept} - {backbone_id})
                    if n_polishing == 0:
                        fallbacks.append("polishing: no read besides the backbone passed the polishing filter; raw read used")
                        return None, 0
                result = subprocess.run(
                    ["racon", "-u", "-t", str(self.threads), str(reads_fq), str(overlaps), str(target_fa)],
                    capture_output=True, timeout=self.assembly_timeout,
                )
            except subprocess.TimeoutExpired:
                logger.warning(f"polishing timed out in round {round_} in {work_dir}")
                fallbacks.append(f"polishing: timed out after {self.assembly_timeout} s in round {round_}; {kept_from}")
                break
            except OSError:
                fallbacks.append(f"polishing: could not run in round {round_}; {kept_from}")
                break
            lines = result.stdout.decode().splitlines()
            if result.returncode != 0 or len(lines) < 2:
                fallbacks.append(f"polishing: racon gave no sequence in round {round_}; {kept_from}")
                break
            polished = "".join(lines[1:])
        return polished, n_polishing

    def _group_copies(self, records: list[dict], work_dir: Path, min_identity: float) -> None:
        """Share circle evidence between the copies of one element in a sample.

        A circle read fits every copy of its element equally well and the mapper
        gives it to one of them, so the counts per copy mean nothing. Records
        whose sequences match at ``min_identity`` over COPY_MIN_COVERAGE of
        both are one element: each gets the summed counts, the number of
        copies, the group name and evidence_level "element".

        The records go to minimap2 under names set by their sites, not their
        random IDs, and every hit is reported (-N above the number of records):
        minimap2 breaks ties by the query name, so a capped hit list could
        group the copies of a many-copy element differently on every run.
        """
        by_site = sorted((r for r in records if r["is_element"]["sequence"]),
                         key=lambda r: (r["is_element"]["contig"], r["is_element"]["start"],
                                        r["is_element"]["end"], r["is_element"]["sequence"]))
        sequences = {f"r{i:06d}": r["is_element"]["sequence"] for i, r in enumerate(by_site)}
        is_id = {f"r{i:06d}": r["is_id"] for i, r in enumerate(by_site)}
        if len(sequences) < 2:
            return
        fasta = work_dir / "records.fa"
        fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in sequences.items()))
        try:
            result = subprocess.run(
                ["minimap2", "-c", "-X", "-x", "map-ont", "-N", str(len(sequences)), "-p", "0.1",
                 "-t", str(self.threads), str(fasta), str(fasta)],
                capture_output=True, text=True, timeout=self.assembly_timeout * 10,
            )
        except subprocess.TimeoutExpired:
            logger.warning("Copy grouping timed out; records stay ungrouped")
            for record in by_site:
                record.setdefault("fallbacks", []).append(
                    f"copy grouping: timed out after {self.assembly_timeout * 10} s; records ungrouped")
            return
        if result.returncode != 0:
            logger.warning(f"Copy grouping failed; records stay ungrouped: {result.stderr[:200]}")
            for record in by_site:
                record.setdefault("fallbacks", []).append("copy grouping: minimap2 failed; records ungrouped")
            return

        group = {name: name for name in sequences}

        def root(name):
            while group[name] != name:
                name = group[name]
            return name

        for line in result.stdout.splitlines():
            f = line.split("\t")
            matches, block = int(f[9]), int(f[10])
            covered = min((int(f[3]) - int(f[2])) / int(f[1]), (int(f[8]) - int(f[7])) / int(f[6]))
            if matches / block >= min_identity and covered >= COPY_MIN_COVERAGE:
                a, b = root(f[0]), root(f[5])
                group[max(a, b)] = min(a, b)

        members: dict[str, list[dict]] = {}
        for name, record in zip(sequences, by_site):
            members.setdefault(is_id[root(name)], []).append(record)
        for name, copies in members.items():
            if len(copies) < 2:
                continue
            best = max(copies, key=lambda r: r["circle_evidence"]["n_tail_head_reads"])["circle_evidence"]
            shared = {
                key: sum(r["circle_evidence"][key] for r in copies)
                for key in ("n_tail_head_reads", "n_tail_head_clipped_reads", "n_multipass_circle_reads",
                            "n_genome_head_reads", "n_tail_genome_reads")
            }
            read_ids = [i for r in copies for i in r["circle_evidence"]["tail_head_read_ids"]]
            multipass_ids = [i for r in copies for i in r["circle_evidence"]["multipass_read_ids"]]
            for record in copies:
                record["n_copies"] = len(copies)
                record["element_group"] = name
                record["circle_evidence"] = {
                    **best, **shared, "tail_head_read_ids": read_ids, "multipass_read_ids": multipass_ids,
                    "evidence_level": "element",
                }
                record["evidence"] = "tail_head_reads" if shared["n_tail_head_reads"] > 0 else "none"

    def _flag_tandem(self, records: list[dict], reference: Optional[Path], work_dir: Path) -> None:
        """Mark records that sit beside their own copy in the reference.

        Reads across the junction of a tandem duplication, or through a tandem
        array, look like tail-head and multi-pass circle reads. A record whose
        sequence covers at least LOCAL_COPY_MIN_COVERAGE of itself on reference
        stretches that reach within LOCAL_COPY_WINDOW bp of its site (minimap2 asm20) gets
        ``tandem_confounded`` True in its circle evidence, and so do the other
        copies its counts are shared with. Counts are kept; the flag is None
        when there is no reference or the alignment failed.

        Each record is aligned only to the reference around its own site. Against
        the whole genome, a part of the record with more copies than minimap2
        reports (-N) loses hits by a tie-break seeded with the query name, so the
        copy beside the site could be dropped or kept depending on the record's
        random ID.
        """
        sequences = {r["is_id"]: r["is_element"]["sequence"] for r in records if r["is_element"]["sequence"]}
        for record in records:
            record["circle_evidence"]["tandem_confounded"] = None
            record["circle_evidence"]["local_copy_fraction"] = None
        if not sequences or not reference or not Path(reference).exists():
            return
        genome = pysam.FastaFile(str(reference))
        lengths = dict(zip(genome.references, genome.lengths))
        query_fa, target_fa = work_dir / "local_copy_record.fa", work_dir / "local_copy_site.fa"
        confounded_groups = set()
        for record in records:
            name = record["is_id"]
            if name not in sequences:
                continue
            sequence, contig, pos = sequences[name], record["is_element"]["contig"], record["is_element"]["start"]
            # an alignment ending within the window of the site spans at most about one record
            # length (more with indels), so twice the length on each side holds all of them
            reach = 2 * len(sequence) + LOCAL_COPY_WINDOW
            offset, stop = max(0, pos - reach), min(lengths.get(contig, 0), pos + reach)
            spans = []
            if stop > offset:
                query_fa.write_text(f">record\n{sequence}\n")
                target_fa.write_text(f">site\n{genome.fetch(contig, offset, stop)}\n")
                try:
                    result = subprocess.run(
                        ["minimap2", "-c", "-x", "asm20", "-N", "50", "-p", "0.3", "-t", "1",
                         str(target_fa), str(query_fa)],
                        capture_output=True, text=True, timeout=self.assembly_timeout,
                    )
                except subprocess.TimeoutExpired:
                    logger.warning(f"Local copy search timed out for {name}; tandem flag left unset")
                    record.setdefault("fallbacks", []).append(
                        f"local copy search: timed out after {self.assembly_timeout} s; tandem flag unset")
                    continue
                if result.returncode != 0:
                    logger.warning(f"Local copy search failed for {name}; tandem flag left unset: {result.stderr[:200]}")
                    record.setdefault("fallbacks", []).append("local copy search: minimap2 failed; tandem flag unset")
                    continue
                for line in result.stdout.splitlines():
                    f = line.split("\t")
                    if min(abs(offset + int(f[7]) - pos), abs(offset + int(f[8]) - pos)) <= LOCAL_COPY_WINDOW:
                        spans.append((int(f[2]), int(f[3])))
            covered, end = 0, 0
            for start, stop in sorted(spans):
                covered += max(0, stop - max(start, end))
                end = max(end, stop)
            fraction = covered / len(sequence)
            record["circle_evidence"]["local_copy_fraction"] = round(fraction, 3)
            record["circle_evidence"]["tandem_confounded"] = fraction >= LOCAL_COPY_MIN_COVERAGE
            if fraction >= LOCAL_COPY_MIN_COVERAGE:
                confounded_groups.add(record["element_group"])
        for record in records:
            if record["element_group"] in confounded_groups:
                record["circle_evidence"]["tandem_confounded"] = True

    def _format_record(
        self,
        is_info: dict,
        is_seq: str,
        upstream: str,
        downstream: str,
        sample_id: str,
        assembly_method: str,
        sequence_read_id: str,
        n_reads: int,
    ) -> dict:
        """Build ISExtractor-compatible record dict."""
        return {
            "is_id": is_info["is_uuid"],
            "sample_id": sample_id,
            "organism": "",
            "is_element": {
                "sequence": is_seq,
                "length": len(is_seq),
                "contig": is_info["chrom"],
                "start": is_info["start"],
                "end": is_info["end"],
                "strand": "+",
            },
            "flanking_upstream": {
                "sequence": upstream,
                "length": len(upstream),
            },
            "flanking_downstream": {
                "sequence": downstream,
                "length": len(downstream),
            },
            "insertion_site": {
                "contig": is_info["chrom"],
                "pos_5p": is_info["start"],
                "pos_3p": is_info["end"],
            },
            "circle_evidence": {
                "n_tail_head_reads": is_info["n_tail_head_reads"],
                # Reads that cross the junction but continue outside the element: copies
                # side by side in the genome, not a circle.
                "n_tail_head_clipped_reads": is_info.get("n_tail_head_clipped_reads", 0),
                # Reads longer than the element that cross the junction and whose clipped ends
                # go round the element again: likely a circle read more than once, kept apart
                # because a tandem array of three or more copies looks the same.
                "n_multipass_circle_reads": is_info.get("n_multipass_circle_reads", 0),
                "multipass_read_ids": is_info.get("multipass_read_ids", []),
                "n_genome_head_reads": is_info["n_genome_head_reads"],
                "n_tail_genome_reads": is_info["n_tail_genome_reads"],
                "example_th_read": is_info.get("example_th_read", ""),
                "example_th_read_id": is_info.get("example_th_read_id", ""),
                "junction_sequence": is_info.get("junction_seq", ""),
                "target_duplication": is_info.get("target_duplication", ""),
                "tail_head_read_ids": is_info.get("tail_head_read_ids", []),
                # Becomes "element" when the counts are shared by all copies of the element.
                "evidence_level": "insertion",
            },
            "support_read_ids": is_info.get("support_read_ids", []),
            "n_copies": 1,
            "element_group": is_info["is_uuid"],
            "assembly_method": assembly_method,
            # The one read the sequence was taken from (empty for an assembly or the caller's
            # consensus), and how many reads it was built from (at most MAX_ELEMENT_READS).
            "sequence_read_id": sequence_read_id,
            "n_element_reads": n_reads,
            # Later steps may replace "none" with "is_reference_hit" or "transposase_domain".
            "evidence": "tail_head_reads" if is_info["n_tail_head_reads"] > 0 else "none",
        }

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def run_sample(
        self,
        circle_dir: Path,
        sample_id: str,
        platform: str = "OXFORD_NANOPORE",
        reference: Optional[Path] = None,
        preset: str = DEFAULT_MINIMAP2_PRESET,
    ) -> Optional[Path]:
        """Run IS formatting for one sample's circle detection output.

        Args:
            circle_dir: Path to the sample's circle output directory
                (contains *_circle_summary.tsv and *.circle.sorted.bam).
            sample_id: Sample accession.
            reference: the sample's reference FASTA, to flag records beside their own copy.
            preset: the minimap2 preset the sample's reads were aligned with; polishing uses it.

        Returns:
            Path to output directory containing JSON/TSV, or None on failure.
        """
        circle_dir = Path(circle_dir)

        # 1. Find and load circle summary
        summary_tsv = circle_dir / f"{sample_id}_circle_summary.tsv"
        if not summary_tsv.exists():
            # Fall back to glob for legacy layouts
            summary_files = list(circle_dir.glob("*_circle_summary.tsv"))
            if not summary_files:
                logger.warning(
                    f"No circle summary TSV found in {circle_dir}, skipping"
                )
                return None
            summary_tsv = summary_files[0]

        # A sample without elements or records is finished, not failed.
        sample_out = self.output_dir / sample_id
        sample_out.mkdir(parents=True, exist_ok=True)
        is_entries = self._load_circle_summary(summary_tsv)
        if not is_entries:
            logger.warning(f"No IS elements for {sample_id}, nothing to format")
            return sample_out

        # 2. Discover BAMs
        bam_path = circle_dir / f"{sample_id}.circle.sorted.bam"
        if bam_path.exists():
            bam_paths = [bam_path]
        else:
            bam_paths = sorted(circle_dir.glob("*.circle.sorted.bam"))
        if not bam_paths:
            logger.warning(f"No circle BAMs found in {circle_dir}, skipping")
            return None

        logger.info(
            f"Formatting {len(is_entries)} IS elements for {sample_id} "
            f"using {len(bam_paths)} BAM(s); polishing preset {preset}"
        )

        # 3. Set up output directory
        # assembly and polishing work: node-local scratch of the job when $CYCLE_TMP is set
        assembly_dir = Path(os.environ["CYCLE_TMP"]) / sample_id / "assembly" if os.environ.get("CYCLE_TMP") else sample_out / "assembly"
        assembly_dir.mkdir(parents=True, exist_ok=True)

        # 4. Extract all reads from BAMs in a single pass, grouped by UUID
        all_uuids = {e["is_uuid"] for e in is_entries if e.get("consensus")}
        support_names = {name for e in is_entries for name in e["support_read_ids"]}
        reads_by_uuid, confident, by_name = self._extract_all_reads(bam_paths, all_uuids, support_names)

        # 5. Process each IS element
        records: list[dict] = []
        for is_info in is_entries:
            uuid = is_info["is_uuid"]
            uuid_prefix = uuid[:12]
            consensus_seq = is_info["consensus"]

            if not consensus_seq:
                logger.debug(f"No consensus for {uuid}, skipping")
                continue

            # Set up per-IS working directory
            is_work = assembly_dir / uuid_prefix
            is_work.mkdir(parents=True, exist_ok=True)

            # Reads of this insertion. The caller's supporting reads cross this locus in the
            # genome alignment, so they belong to it even when the element has other copies.
            # Without them, use the reads mapped to this element's bait: those with MAPQ above
            # 0 if there are any, otherwise all of them, in which case a read may come from
            # another copy and its flanks cannot be given to this locus.
            ambiguous = False
            # Sniffles lists the reads in a different order on every run; sort them so the
            # assembly and polishing get the same input each time.
            reads = [by_name[name] for name in sorted(is_info["support_read_ids"]) if name in by_name]
            if not reads:
                reads = reads_by_uuid.get(uuid, [])
                sure = [read for read in reads if read[0] in confident.get(uuid, ())]
                if sure:
                    reads = sure
                else:
                    ambiguous = bool(reads)
            # At most MAX_ELEMENT_READS, by lowest name hash, in name order: the evidence slice keeps
            # these reads, so a rerun from it assembles from the same reads in the same order.
            reads = sorted(sorted(reads, key=lambda read: hashlib.md5(read[0].encode()).hexdigest())[:MAX_ELEMENT_READS])

            is_seq = ""
            upstream = ""
            downstream = ""
            assembly_method = "none"
            sequence_read_id = ""
            n_polishing = 0
            fallbacks: list[str] = []

            if len(reads) < self.min_reads:
                fallbacks.append(f"assembly: {len(reads)} reads, fewer than {self.min_reads}")
            else:
                # Try assembly
                fastq_path = is_work / "reads.fq"
                with open(fastq_path, "w") as fh:
                    for read_id, seq, qual in reads:
                        fh.write(f"@{read_id}\n{seq}\n+\n{qual}\n")

                contig = self._assemble_reads(fastq_path, is_work, fallbacks)
                if contig is not None:
                    loc = self._locate_is_in_contig(contig, consensus_seq, is_work, fallbacks)
                    if loc is not None:
                        is_seq, upstream, downstream = self._element_and_flanks(contig, loc, self.flank_size)
                        assembly_method = "assembly"
                    else:
                        fallbacks.append("assembly: element not found in the contig")
                        logger.debug(
                            f"  {uuid_prefix}: assembly OK, "
                            f"IS={len(is_seq)}bp, "
                            f"up={len(upstream)}bp, "
                            f"down={len(downstream)}bp"
                        )

            # Fallback: use longest read
            if assembly_method == "none":
                fallback = self._fallback_flanks_from_longest_read(
                    reads, consensus_seq, is_work, self.flank_size, fallbacks, preset,
                )
                if fallback is not None:
                    is_seq, upstream, downstream, assembly_method, sequence_read_id, n_polishing = fallback
                    logger.debug(
                        f"  {uuid_prefix}: fallback to {assembly_method}, "
                        f"IS={len(is_seq)}bp, "
                        f"up={len(upstream)}bp, "
                        f"down={len(downstream)}bp"
                    )

            # No read gave the element: keep the caller's sequence, without flanks.
            if assembly_method == "none":
                is_seq = consensus_seq
                assembly_method = "called_consensus"
                fallbacks.append("no read gave the element; called consensus used")

            if ambiguous:
                upstream = downstream = ""
            record = self._format_record(
                is_info, is_seq, upstream, downstream,
                sample_id, assembly_method, sequence_read_id, len(reads),
            )
            record["flank_status"] = "ambiguous" if ambiguous else "ok" if upstream and downstream else "missing"
            # every step that failed or timed out, and what was used instead, in order
            record["fallbacks"] = fallbacks
            record["element_read_ids"] = [read[0] for read in reads]
            # reads other than the backbone read that polished it (0: not a polished read)
            record["n_polishing_reads"] = n_polishing
            records.append(record)

        self._group_copies(records, assembly_dir, COPY_MIN_IDENTITY.get(platform, COPY_MIN_IDENTITY["OXFORD_NANOPORE"]))
        self._flag_tandem(records, reference, assembly_dir)

        # 6. Write outputs
        if not records:
            logger.warning(f"No IS records produced for {sample_id}")
            return sample_out

        json_path = sample_out / f"{sample_id}_is_records.json"
        with open(json_path, "w") as fh:
            json.dump(records, fh, indent=2)
        logger.info(f"Wrote {len(records)} records to {json_path}")

        tsv_path = sample_out / f"{sample_id}_is_records.tsv"
        _write_tsv(tsv_path, records)
        logger.info(f"Wrote {len(records)} rows to {tsv_path}")

        # Summary
        by_method = {}
        for r in records:
            m = r["assembly_method"]
            by_method[m] = by_method.get(m, 0) + 1
        method_str = ", ".join(f"{k}={v}" for k, v in sorted(by_method.items()))
        logger.info(
            f"IS formatting for {sample_id}: {len(records)} records ({method_str})"
        )

        return sample_out

    def run_batch(
        self,
        circle_results: dict[str, Optional[Path]],
        parallel: int = 1,
        platforms: Optional[dict[str, str]] = None,
        references: Optional[dict[str, Path]] = None,
        presets: Optional[dict[str, str]] = None,
    ) -> dict[str, Optional[Path]]:
        """Run IS formatting for all samples.

        Args:
            circle_results: sample_id -> circle output directory mapping.
            parallel: Number of samples to process in parallel.

        Returns:
            Dict mapping sample_id -> formatter output directory (or None).
        """
        results: dict[str, Optional[Path]] = {}

        # Collect tasks
        tasks: list[tuple[str, Path]] = []
        for sample_id, circle_dir in circle_results.items():
            if not circle_dir:
                results[sample_id] = None
                continue
            circle_dir = Path(circle_dir)
            if not circle_dir.exists():
                logger.warning(
                    f"Circle dir does not exist for {sample_id}: {circle_dir}"
                )
                results[sample_id] = None
                continue
            tasks.append((sample_id, circle_dir))

        logger.info(f"Running IS formatting for {len(tasks)} samples")

        if parallel <= 1:
            for sample_id, circle_dir in tasks:
                try:
                    out = self.run_sample(
                        circle_dir=circle_dir,
                        sample_id=sample_id,
                        platform=(platforms or {}).get(sample_id, "OXFORD_NANOPORE"),
                        reference=(references or {}).get(sample_id),
                        preset=(presets or {}).get(sample_id) or DEFAULT_MINIMAP2_PRESET,
                    )
                    results[sample_id] = out
                except Exception as exc:
                    logger.error(
                        f"IS formatting failed for {sample_id}, skipping: {exc}"
                    )
                    results[sample_id] = None
        else:
            logger.info(
                f"Running {len(tasks)} samples with {parallel} in parallel"
            )
            with ProcessPoolExecutor(max_workers=parallel) as pool:
                futures = {}
                for sample_id, circle_dir in tasks:
                    fut = pool.submit(
                        _run_formatter_worker,
                        sample_id=sample_id,
                        circle_dir=circle_dir,
                        output_dir=self.output_dir,
                        flank_size=self.flank_size,
                        min_reads=self.min_reads,
                        assembly_timeout=self.assembly_timeout,
                        min_entropy=self.min_entropy,
                        require_th_reads=self.require_th_reads,
                        threads=self.threads,
                        platform=(platforms or {}).get(sample_id, "OXFORD_NANOPORE"),
                        reference=(references or {}).get(sample_id),
                        preset=(presets or {}).get(sample_id) or DEFAULT_MINIMAP2_PRESET,
                    )
                    futures[fut] = sample_id

                for fut in as_completed(futures):
                    sample_id = futures[fut]
                    try:
                        out = fut.result()
                        results[sample_id] = out
                        if out:
                            logger.info(f"  -> {out}")
                    except Exception as exc:
                        logger.error(
                            f"IS formatter worker failed for {sample_id}: {exc}"
                        )
                        results[sample_id] = None

        ok = sum(1 for v in results.values() if v)
        logger.info(
            f"IS formatting complete: {ok}/{len(results)} samples processed"
        )
        return results


# ------------------------------------------------------------------
# Module-level helpers
# ------------------------------------------------------------------

def _run_formatter_worker(
    sample_id: str,
    circle_dir: Path,
    output_dir: Path,
    flank_size: int,
    min_reads: int,
    assembly_timeout: int,
    min_entropy: float,
    require_th_reads: bool,
    threads: int,
    platform: str,
    reference: Optional[Path] = None,
    preset: str = DEFAULT_MINIMAP2_PRESET,
) -> Optional[Path]:
    """Standalone worker function for parallel IS formatting."""
    formatter = ISFormatter(
        output_dir=str(output_dir),
        flank_size=flank_size,
        min_reads=min_reads,
        assembly_timeout=assembly_timeout,
        min_entropy=min_entropy,
        require_th_reads=require_th_reads,
        threads=threads,
    )
    return formatter.run_sample(
        circle_dir=circle_dir,
        sample_id=sample_id,
        platform=platform,
        reference=reference,
        preset=preset,
    )


def _write_tsv(path: Path, records: list[dict]) -> None:
    """Flatten ISExtractor-compatible records to TSV."""
    columns = [
        "is_id", "sample_id", "is_sequence", "is_length",
        "contig", "start", "end", "strand",
        "upstream_seq", "upstream_len",
        "downstream_seq", "downstream_len",
        "n_th_reads", "n_gh_reads", "n_tg_reads",
        "example_th_seq",
        "assembly_method",
        "evidence", "target_duplication", "junction_seq", "example_th_read_id",
        "tail_head_read_ids", "sequence_read_id", "n_element_reads", "n_polishing_reads",
        "flank_status", "n_copies", "element_group", "evidence_level", "n_th_clipped_reads",
        "n_multipass_reads", "multipass_read_ids", "support_read_ids",
        "tandem_confounded", "local_copy_fraction", "fallbacks",
    ]

    rows: list[dict] = []
    for rec in records:
        rows.append({
            "is_id": rec["is_id"],
            "sample_id": rec["sample_id"],
            "is_sequence": rec["is_element"]["sequence"],
            "is_length": rec["is_element"]["length"],
            "contig": rec["is_element"]["contig"],
            "start": rec["is_element"]["start"],
            "end": rec["is_element"]["end"],
            "strand": rec["is_element"]["strand"],
            "upstream_seq": rec["flanking_upstream"]["sequence"],
            "upstream_len": rec["flanking_upstream"]["length"],
            "downstream_seq": rec["flanking_downstream"]["sequence"],
            "downstream_len": rec["flanking_downstream"]["length"],
            "n_th_reads": rec["circle_evidence"]["n_tail_head_reads"],
            "n_gh_reads": rec["circle_evidence"]["n_genome_head_reads"],
            "n_tg_reads": rec["circle_evidence"]["n_tail_genome_reads"],
            "example_th_seq": rec["circle_evidence"]["example_th_read"],
            "assembly_method": rec["assembly_method"],
            "evidence": rec["evidence"],
            "target_duplication": rec["circle_evidence"]["target_duplication"],
            "junction_seq": rec["circle_evidence"]["junction_sequence"],
            "example_th_read_id": rec["circle_evidence"]["example_th_read_id"],
            "tail_head_read_ids": ",".join(rec["circle_evidence"]["tail_head_read_ids"]),
            "sequence_read_id": rec["sequence_read_id"],
            "n_element_reads": rec["n_element_reads"],
            "n_polishing_reads": rec.get("n_polishing_reads", 0),
            "flank_status": rec["flank_status"],
            "n_copies": rec["n_copies"],
            "element_group": rec["element_group"],
            "evidence_level": rec["circle_evidence"]["evidence_level"],
            "n_th_clipped_reads": rec["circle_evidence"]["n_tail_head_clipped_reads"],
            "n_multipass_reads": rec["circle_evidence"]["n_multipass_circle_reads"],
            "multipass_read_ids": ",".join(rec["circle_evidence"]["multipass_read_ids"]),
            "support_read_ids": ",".join(rec["support_read_ids"]),
            "tandem_confounded": rec["circle_evidence"].get("tandem_confounded"),
            "local_copy_fraction": rec["circle_evidence"].get("local_copy_fraction"),
            "fallbacks": "; ".join(rec["fallbacks"]),
        })

    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=columns, delimiter="\t", extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)
