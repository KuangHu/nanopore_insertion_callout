#!/usr/bin/env python3
"""Give records rerun from evidence slices their samples' full-depth counts, and mark their own
counts as recomputed from a slice (capped when the slice was).

Usage:
    python scripts/attach_full_depth_counts.py --sample-list samples.tsv --records-dir is_formatter_output \
        --slice-dir evidence_slices

Each record gets ``full_depth_counts`` (from <slice-dir>/<sample>/<sample>.full_depth_counts.tsv,
written when the slice was made from the full data) and ``counts_basis`` = {"source":
"evidence_slice", "cap": <the slice's cap>, "capped": <cap set>}. A record whose existing
``full_depth_counts`` differ stops the script; nothing replaces full-depth counts. Exits 1 when a
sample has no counts table or its records could not be given them.
"""

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from cycle.evidence_slice import attach_counts


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("--sample-list", "--records-dir", "--slice-dir"):
        parser.add_argument(name, required=True)
    args = parser.parse_args()
    with open(args.sample_list, newline="") as handle:
        samples = [row["srr_accession"] for row in csv.DictReader(handle, delimiter="\t")]
    failed = 0
    for sid in samples:
        slice_dir = Path(args.slice_dir) / sid
        try:
            cap = json.loads((slice_dir / f"{sid}.evidence.json").read_text())["cap"]
            n = attach_counts(Path(args.records_dir) / sid, slice_dir, sid,
                              {"source": "evidence_slice", "cap": cap, "capped": cap is not None})
            print(f"{sid}: {n} records given full-depth counts (slice cap {cap})")
        except (OSError, KeyError, RuntimeError) as exc:
            print(f"{sid}: {exc}", file=sys.stderr)
            failed += 1
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
