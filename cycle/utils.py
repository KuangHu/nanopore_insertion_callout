"""Shared utility functions used across Cycle subpackages."""

import os
import re
from pathlib import Path


def sort_temp(name: str) -> list[str]:
    """samtools sort options putting its spill files in $CYCLE_TMP (node-local scratch of the job), or
    none, which leaves them beside the output."""
    tmp = os.environ.get("CYCLE_TMP")
    return ["-T", str(Path(tmp) / f"{name}.sort")] if tmp else []


# Time limit for mapping one sample's reads in the circle and partial-circle steps. Over stage 1 and
# tier 1a (5,854 samples) mapping took a median 1.2 min per Gb and 29 min per Gb at the 99.9th percentile;
# two runs whose baits carry long microsatellites took 4 and 10 h. The limit ends those two only.
MAPPING_TIME_FLOOR = 90 * 60
MAPPING_TIME_PER_GB = 30 * 60
# Written into the sample's step folder when its mapping hit the limit; holds the reason for the status table
MAPPING_TIME = "MAPPING_TIME"


def mapping_time_limit(total_bases, fastq: str | Path) -> int:
    """Seconds allowed for mapping one sample's reads: 90 min, or 30 min per Gb when that is more. The size
    is the run's total_bases from the sample list; without it (a list with no such column, an empty value)
    the FASTQ's size in GB stands in."""
    try:
        gb = float(total_bases) / 1e9
    except (TypeError, ValueError):
        gb = 0.0
    if not gb > 0:  # also NaN
        gb = Path(fastq).stat().st_size / 1e9
    return max(MAPPING_TIME_FLOOR, round(MAPPING_TIME_PER_GB * gb))


def slugify(name: str) -> str:
    """Convert organism name to a filesystem-safe slug."""
    slug = name.lower().strip()
    slug = re.sub(r"[^a-z0-9]+", "_", slug)
    return slug.strip("_")


def find_fastq(fastq_dir: str | Path, sample_id: str) -> Path | None:
    """Find FASTQ file for a sample, trying common naming patterns."""
    fastq_dir = Path(fastq_dir)
    # Mates the download step did not join (it joins long reads and refuses short ones) are not
    # reduced to their first file
    if (fastq_dir / f"{sample_id}_1.fastq.gz").is_file() and (fastq_dir / f"{sample_id}_2.fastq.gz").is_file():
        raise ValueError(f"Paired FASTQ files for {sample_id} were not joined into one file")
    for pattern in (
        f"{sample_id}.fastq.gz",
        f"{sample_id}.fastq",
        f"{sample_id}_1.fastq.gz",
        f"{sample_id}_pass.fastq.gz",
    ):
        path = fastq_dir / pattern
        if path.is_file():
            return path

    # Require a delimiter after the complete sample ID: SRR123 must never
    # select SRR1234. Exclude unfinished downloads and ambiguous shard sets.
    name_pattern = re.compile(
        re.escape(sample_id) + r"(?:[_.-][A-Za-z0-9_.-]+)?\.(?:fastq|fq)(?:\.gz)?$"
    )
    matches = sorted(
        p for p in fastq_dir.iterdir()
        if p.is_file() and name_pattern.fullmatch(p.name)
    ) if fastq_dir.is_dir() else []
    if len(matches) > 1:
        raise ValueError(f"Ambiguous FASTQ files for {sample_id}: {matches}")
    if len(matches) == 1:
        return matches[0]

    return None
