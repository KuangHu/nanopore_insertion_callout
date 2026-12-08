"""Random read sampling of a FASTQ stream with a fixed seed (the download of a run with downsample_bases).

Reads FASTQ on stdin and writes each read to stdout with probability --fraction: one draw per read, in the order
the reads come, from Python's Mersenne Twister seeded with --seed (random.Random(seed).random() < fraction), so the
same stream and seed always give the same reads. Every read is counted, kept or not; the counts go to --counts as
JSON: reads and bases before (the whole stream) and after (the reads written). A record cut short (fewer than four
lines at the end) exits 1. Standalone (no package import): run_pipeline's download runs it inside a shell pipeline,
between the FASTQ writer and pigz.
usage: <FASTQ writer> | python downsample.py --fraction F --seed S --counts counts.json | pigz > reads.fastq.gz
"""
import argparse
import json
import os
import random
import sys


def sample(src, out, fraction: float, seed: int) -> dict:
    rng = random.Random(seed)
    reads = bases = kept = kept_bases = 0
    while True:
        header = src.readline()
        if not header:
            break
        seq, plus, qual = src.readline(), src.readline(), src.readline()
        if not qual:
            raise SystemExit(f"FASTQ record {reads + 1} cut short")
        n = len(seq.rstrip(b"\r\n"))
        reads += 1
        bases += n
        if rng.random() < fraction:
            out.write(header + seq + plus + qual)
            kept += 1
            kept_bases += n
    return {"reads_before": reads, "bases_before": bases, "reads_after": kept, "bases_after": kept_bases}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--fraction", type=float, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args()
    with open(sys.stdin.fileno(), "rb", buffering=1 << 20, closefd=False) as src, \
            open(sys.stdout.fileno(), "wb", buffering=1 << 20, closefd=False) as out:
        counts = sample(src, out, args.fraction, args.seed)
    pending = f"{args.counts}.pending"
    with open(pending, "w") as handle:
        json.dump(counts, handle)
    os.replace(pending, args.counts)
