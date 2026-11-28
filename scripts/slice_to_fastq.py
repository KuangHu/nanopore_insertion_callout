#!/usr/bin/env python3
"""Give back a sample's reads from its evidence slice, as FASTQ (gzip when the name ends in .gz).

Usage:
    python scripts/slice_to_fastq.py <sample>.evidence.cram <out.fastq.gz>

Use this, not samtools fastq: samtools 1.17 drops records that share a name with the one before,
as CLR subreads of one ZMW do.
"""

import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from cycle.evidence_slice import restore_fastq


def main() -> None:
    cram, out = sys.argv[1], sys.argv[2]
    opener = gzip.open if out.endswith(".gz") else open
    n = 0
    with opener(out, "wt") as sink:
        for name, seq, qual in restore_fastq(Path(cram)):
            sink.write(f"@{name}\n{seq}\n+\n{qual}\n")
            n += 1
    print(f"{n} reads -> {out}")


if __name__ == "__main__":
    main()
