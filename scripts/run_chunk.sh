#!/bin/bash
# One chunk from download to deletion, gated on its samples' outputs.
#
# usage: bash scripts/run_chunk.sh <sample tsv> <chunk dir>
# Needs in the environment: ISFINDER_FASTA, TNP_HMM (Pfam transposase models), KEEP_FAILED_DIR
# (run-wide folder for the data of the first failures of each step), and the pipeline's tools on PATH.
# Sizes (defaults: a whole 56-core, 250 GB node; for four chunks on one node use
# THREADS=14 SORT_MEM=1G PAR=2 PAR_THREADS=7 PAR20=5):
#   THREADS      minimap2/samtools threads for index and alignment     (52)
#   SORT_MEM     samtools sort memory per thread                        (4G)
#   PAR          samples at a time in Sniffles/circle/format            (7)
#   PAR_THREADS  threads per such sample, and for partial circles       (8)
#   PAR20        samples at a time in ORF/evidence/guide/slice          (20)
#   KEEP_FAILED_N failures per step kept in full, run-wide             (5)
#
# Steps: download (NCBI first, retried by method, bases checked), index, align, Sniffles + circle +
# format, ORF, element evidence, guide, partial circles, evidence slices. Then the gate
# (scripts/chunk_status.py): samples whose step was killed for memory are run once more from
# alignment with four times the sort memory and half the parallelism, and the gate runs again.
# Last, scripts/delete_sample_reads.py removes reads and BAMs as the gate's status allows.
# Exits with the final gate's code: 0 only when every sample is done or excluded.
set -uo pipefail
TSV=$(readlink -f "$1"); OUT=$(readlink -f "$2")
: "${ISFINDER_FASTA:?}" "${TNP_HMM:?}" "${KEEP_FAILED_DIR:?}"
THREADS=${THREADS:-52}; SORT_MEM=${SORT_MEM:-4G}; PAR=${PAR:-7}; PAR_THREADS=${PAR_THREADS:-8}; PAR20=${PAR20:-20}
CODE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
mkdir -p "$OUT"; cd "$OUT"
LOG=$OUT/chunk.log

steps() {  # <sample tsv> <sort memory> <parallel>: every step after the download
  local tsv=$1 sm=$2 par=$3 d="--fastq-dir $OUT/sra_downloads --ref-dir $OUT/reference_genomes --align-dir $OUT/alignments"
  python "$CODE/scripts/run_pipeline.py" --metadata "$tsv" $d --steps resolve index --threads "$THREADS" --sort-memory "$sm"
  python "$CODE/scripts/run_pipeline.py" --metadata "$tsv" $d --steps align --threads "$THREADS" --sort-memory "$sm"
  python "$CODE/scripts/run_pipeline.py" --metadata "$tsv" $d --sniffles-dir "$OUT/sniffles_output" --circle-dir "$OUT/circle_output" \
    --formatter-dir "$OUT/is_formatter_output" --steps sniffles circle format --parallel "$par" --threads "$PAR_THREADS"
  python "$CODE/scripts/run_orf_annotator.py" --input-dir "$OUT/is_formatter_output" --sample-list "$tsv" --parallel "$PAR20"
  python "$CODE/scripts/run_element_evidence.py" --input-dir "$OUT/is_formatter_output" --sample-list "$tsv" \
    --isfinder-fasta "$ISFINDER_FASTA" --transposase-hmm "$TNP_HMM" --db-dir "$OUT/isfinder_db" --parallel "$PAR20"
  python "$CODE/scripts/run_guide_finder.py" --input-dir "$OUT/is_formatter_output" --sample-list "$tsv" --parallel "$PAR20"
  python "$CODE/scripts/run_partial_circle_batch.py" --input-dir "$OUT/is_formatter_output" --sample-list "$tsv" \
    --fastq-dir "$OUT/sra_downloads" --output-dir "$OUT/partial_circle_output" --threads "$PAR_THREADS"
  python "$CODE/scripts/run_evidence_slice.py" --sample-list "$tsv" --fastq-dir "$OUT/sra_downloads" --align-dir "$OUT/alignments" \
    --sniffles-dir "$OUT/sniffles_output" --circle-dir "$OUT/circle_output" --partial-dir "$OUT/partial_circle_output" \
    --out-dir "$OUT/evidence_slices" --parallel "$PAR20" ${SLICE_OPTS:-}
}

gate() {
  python "$CODE/scripts/chunk_status.py" --sample-list "$TSV" --chunk-dir "$OUT" --log "$LOG" --out "$OUT/sample_status.tsv"
}

{
  git -C "$CODE" rev-parse HEAD > "$OUT/code_commit.txt" 2>/dev/null
  python "$CODE/scripts/run_pipeline.py" --metadata "$TSV" --fastq-dir "$OUT/sra_downloads" --ref-dir "$OUT/reference_genomes" \
    --align-dir "$OUT/alignments" --steps download
  steps "$TSV" "$SORT_MEM" "$PAR"
  gate
  if [ $? -ne 0 ] && awk -F'\t' 'NR>1 && $2=="failed" && $5=="yes"' "$OUT/sample_status.tsv" | grep -q .; then
    awk -F'\t' 'NR==FNR{if($2=="failed" && $5=="yes") retry[$1]=1; next} FNR==1 || retry[$1]' \
      "$OUT/sample_status.tsv" "$TSV" > "$OUT/memory_retry.tsv"
    echo "memory retry: $(($(wc -l < "$OUT/memory_retry.tsv") - 1)) samples"
    big=$(( ${SORT_MEM%G} * 4 ))G
    steps "$OUT/memory_retry.tsv" "$big" "$(( PAR > 1 ? PAR / 2 : 1 ))"
    gate
  fi
  GATE=$?
  python "$CODE/scripts/delete_sample_reads.py" --sample-list "$TSV" --slice-dir "$OUT/evidence_slices" \
    --fastq-dir "$OUT/sra_downloads" --align-dir "$OUT/alignments" --circle-dir "$OUT/circle_output" \
    --partial-dir "$OUT/partial_circle_output" --status "$OUT/sample_status.tsv" \
    --keep-failed-dir "$KEEP_FAILED_DIR" --keep-failed-n "${KEEP_FAILED_N:-5}"
  echo "CHUNK_GATE_EXIT=$GATE"
  exit $GATE
} 2>&1 | tee -a "$LOG"
exit "${PIPESTATUS[0]}"
