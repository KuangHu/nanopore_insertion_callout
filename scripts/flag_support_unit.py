#!/usr/bin/env python3
"""Mark each record with the unit its read counts are in: molecules, or reads.

PacBio CLR runs hold several subreads per molecule (one ZMW). The pipeline keeps one read per
ZMW, told by the read names (cycle.preprocess.aligner.one_read_per_zmw). Runs that SRA loaded
from BAM keep no read names, so their subreads cannot be grouped: each subread counts as a read
of its own, and the support counts of their records (and of their circle and partial-circle
evidence) are read-level, not molecule-level. For every CLR sample the align step logs
"<sample>: kept the median-length subread of each ZMW, <out>/<in> reads"; out == in means no two
reads shared a ZMW.

Usage:
    python scripts/flag_support_unit.py --log chunk.log --records-dir is_formatter_output

Every record in <records-dir>/<sample>/<sample>_is_records*.json gets
    support_unit: "read" (CLR, no reads grouped) or "molecule" (nanopore, HiFi, or CLR grouped by ZMW)
    clr_reads_kept: "<out>/<in>" for CLR samples, else null
The JSON files are rewritten in place (running it again gives the same files); the TSV export is
left as it is. <records-dir>/support_unit.tsv lists every sample.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from cycle.provenance import write_provenance  # noqa: E402

LINE = re.compile(r"cycle\.preprocess\.aligner: (\S+): kept the median-length subread of each ZMW, (\d+)/(\d+) reads")


def clr_reads_kept(logs: list[str]) -> dict[str, tuple[int, int]]:
    """sample -> (reads out, reads in) from the align step's lines; a sample's last line wins (retries)."""
    kept = {}
    for log in logs:
        with open(log, errors="replace") as handle:
            for line in handle:
                match = LINE.search(line)
                if match:
                    kept[match.group(1)] = (int(match.group(2)), int(match.group(3)))
    return kept


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--log", nargs="+", required=True, help="log(s) of the run's align step (a chunk's chunk.log)")
    parser.add_argument("--records-dir", required=True, help="the run's is_formatter_output")
    args = parser.parse_args()

    kept = clr_reads_kept(args.log)
    records_dir = Path(args.records_dir)
    rows = []
    for sample_dir in sorted(p for p in records_dir.iterdir() if p.is_dir()):
        sample = sample_dir.name
        counts = kept.get(sample)
        unit = "read" if counts and counts[0] == counts[1] else "molecule"
        value = f"{counts[0]}/{counts[1]}" if counts else None
        for path in sorted(sample_dir.glob(f"{sample}_is_records*.json")):
            records = json.loads(path.read_text())
            for record in records:
                record["support_unit"] = unit
                record["clr_reads_kept"] = value
            pending = path.with_name(f".{path.name}.pending")
            with open(pending, "w") as handle:
                json.dump(records, handle, indent=2)
            os.replace(pending, path)
        rows.append((sample, unit, value or ""))
    with open(records_dir / "support_unit.tsv", "w") as handle:
        handle.write("sample_id\tsupport_unit\tclr_reads_kept\n")
        handle.writelines("\t".join(row) + "\n" for row in rows)
    read_level = sum(row[1] == "read" for row in rows)
    write_provenance([records_dir], "flag_support_unit", vars(args), {"samples": len(rows), "read_level": read_level})
    print(f"{records_dir}: {len(rows)} samples, {read_level} read-level")


if __name__ == "__main__":
    main()
