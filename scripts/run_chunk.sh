#!/bin/bash
# One chunk from download to deletion, gated on its samples' outputs.
#
# usage: bash scripts/run_chunk.sh <sample tsv> <chunk dir>
# Needs in the environment: CYCLE_CLUSTER (the cluster's name, recorded in every provenance file:
# lrc, igi-biotite), ISFINDER_FASTA, TNP_HMM (Pfam transposase models), KEEP_FAILED_DIR
# (run-wide folder for the data of the first failures of each step), DISK_LEDGER and DISK_BUDGET
# (run-wide ledger folder and transient scratch budget in bytes, scripts/disk_budget.py), optionally
# KEPT_CAP (bytes kept on scratch by finished chunks and the failed folder), and the pipeline's tools
# on PATH.
# Disk: the chunk reserves its estimated peak (scripts/disk_budget.py estimate: bytes per base by
# platform, plus 2 GB for references and indexes) before its first download and waits while that does
# not fit; after the download the reservation is raised to the estimate from the downloaded bases when
# that is larger (topup, which never waits). Temporary files (sort spills,
# assembly and polishing) go to a per-chunk folder in the job's node-local temporary folder ($TMPDIR,
# which Slurm puts on /local) when it has LOCAL_MIN_FREE_GB (100) free and the folder can be made,
# else under the chunk; the folder is removed on exit, failure included. Every
# DISK_SAMPLE_SEC (600) the chunk's use by category goes to disk_usage.tsv. At the end the reference
# genomes and indexes are removed (resolve_status.tsv stays), and the reservation is given back,
# keeping a claim for what stays on scratch.
# DISK_RESERVE_SCALE (optional): the factor on the per-run part of both estimates (disk_budget.py estimate
# --scale), for a chunk whose reads and genome BAMs a wrapper has put on node-local disk (symlinked
# sra_downloads and alignments): the reservation then covers only what is on scratch. Unset: as before.
# Sizes (defaults: a whole 56-core, 250 GB node; for four chunks on one node use
# THREADS=14 SORT_MEM=1G PAR=2 PAR_THREADS=7 PAR20=5):
#   THREADS      minimap2/samtools threads for index and alignment     (52)
#   SORT_MEM     samtools sort memory per thread                        (4G)
#   PAR          samples at a time in Sniffles/circle/format            (7)
#   PAR_THREADS  threads per such sample, and for partial circles       (8)
#   PAR20        samples at a time in ORF/evidence/guide/slice          (20)
#   KEEP_FAILED_N failures per step kept in full, run-wide             (5)
# Evidence slices keep at most 30 non-junction reads per call window and per element (--cap 30, the
# cap chosen by slice acceptance); SLICE_OPTS adds options to run_evidence_slice.py (a later --cap wins).
#
# Steps: download (NCBI's AWS bucket first, then prefetch, then ENA; each .sra checked with vdb-validate and its
# FASTQ bases equal to sra-stat's count for the file; PacBio RS files give their subreads), index, align, Sniffles + circle +
# format, ORF, element evidence, guide, partial circles, evidence slices. Then the gate
# (scripts/chunk_status.py): samples whose step was killed for memory are run once more from
# alignment with four times the sort memory and half the parallelism, and the gate runs again.
# Last, scripts/delete_sample_reads.py removes reads and BAMs as the gate's status allows.
# Exits with the final gate's code: 0 only when every sample is done or excluded.
set -uo pipefail
TSV=$(readlink -f "$1"); OUT=$(readlink -f "$2")
: "${CYCLE_CLUSTER:?}" "${ISFINDER_FASTA:?}" "${TNP_HMM:?}" "${KEEP_FAILED_DIR:?}"
export CYCLE_CLUSTER
THREADS=${THREADS:-52}; SORT_MEM=${SORT_MEM:-4G}; PAR=${PAR:-7}; PAR_THREADS=${PAR_THREADS:-8}; PAR20=${PAR20:-20}
: "${DISK_LEDGER:?}" "${DISK_BUDGET:?}"
CODE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
mkdir -p "$OUT"; cd "$OUT"
LOG=$OUT/chunk.log
NAME=$(basename "$OUT")

# Job temporary folders on /local (/local/job<id>, behind each job's /tmp) left by this user's killed
# jobs: emptied when their job is no longer in the queue (the folder itself belongs to /local, which
# only root may change); nothing is touched when squeue cannot be asked
if queued=$(squeue -h -u "$USER" -o %A 2>/dev/null); then
  for stale in /local/job*; do
    [ -d "$stale" ] && [ -O "$stale" ] || continue
    job=${stale#/local/job}
    [ "$job" = "${SLURM_JOB_ID:-}" ] && continue
    grep -qx "$job" <<< "$queued" || { echo "emptying $stale (job $job no longer queued)"; find "$stale" -mindepth 1 -delete 2>/dev/null; }
  done
fi

# Node-local temporary folder, removed on any exit; under the chunk when /local is short or refuses
base=${TMPDIR:-/tmp}
free_gb=$(df -BG --output=avail "$base" 2>/dev/null | tail -1 | tr -dc 0-9)
CYCLE_TMP=""
if [ -n "$free_gb" ] && [ "$free_gb" -ge "${LOCAL_MIN_FREE_GB:-100}" ]; then
  CYCLE_TMP=$(mktemp -d "$base/cycle_${NAME}_XXXX" 2>/dev/null)
fi
if [ -z "$CYCLE_TMP" ]; then
  mkdir -p "$OUT/tmp"; CYCLE_TMP=$(mktemp -d "$OUT/tmp/job_XXXX")
fi
export CYCLE_TMP TMPDIR=$CYCLE_TMP
SAMPLER=""
cleanup() { [ -n "$SAMPLER" ] && kill "$SAMPLER" 2>/dev/null; rm -rf "$CYCLE_TMP"; }
trap cleanup EXIT
trap 'exit 143' TERM INT

# Disk use by category, sampled while the chunk runs
sample_disk() {
  [ -f "$OUT/disk_usage.tsv" ] || printf 'epoch\tdownloads\tbams\tcache\tslices\toutputs\tlocal_tmp\n' > "$OUT/disk_usage.tsv"
  while true; do
    all=$(du -sb "$OUT" 2>/dev/null | cut -f1); dl=$(du -sb "$OUT/sra_downloads" 2>/dev/null | cut -f1)
    bams=$(find "$OUT/alignments" "$OUT/circle_output" "$OUT/partial_circle_output" -name '*.bam*' -printf '%s\n' 2>/dev/null | awk '{s+=$1} END{print s+0}')
    cache=$(du -sbc "$OUT/reference_genomes" "$OUT/isfinder_db" 2>/dev/null | tail -1 | cut -f1)
    slices=$(du -sb "$OUT/evidence_slices" 2>/dev/null | cut -f1); tmp=$(du -sb "$CYCLE_TMP" 2>/dev/null | cut -f1)
    [ "$CYCLE_TMP" = "${CYCLE_TMP#$OUT}" ] || tmp=0  # a fallback folder under the chunk is counted in its outputs
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$(date +%s)" "${dl:-0}" "$bams" "${cache:-0}" "${slices:-0}" \
      "$(( ${all:-0} - ${dl:-0} - bams - ${cache:-0} - ${slices:-0} ))" "${tmp:-0}" >> "$OUT/disk_usage.tsv"
    sleep "${DISK_SAMPLE_SEC:-600}"
  done
}

steps() {  # <sample tsv> <sort memory> <parallel>: every step after the download
  # config/reference_overrides.tsv: organisms whose reference is set by hand (Salmonella Enteritidis: its name query
  # fails at NCBI and the genus fallback gave the Typhimurium genome)
  local tsv=$1 sm=$2 par=$3 d="--fastq-dir $OUT/sra_downloads --ref-dir $OUT/reference_genomes --align-dir $OUT/alignments"
  d="$d --override-tsv $CODE/config/reference_overrides.tsv"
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
    --formatter-dir "$OUT/is_formatter_output" --out-dir "$OUT/evidence_slices" --parallel "$PAR20" --cap 30 ${SLICE_OPTS:-}
}

gate() {
  python "$CODE/scripts/chunk_status.py" --sample-list "$TSV" --chunk-dir "$OUT" --log "$LOG" --out "$OUT/sample_status.tsv"
}

{
  trap cleanup EXIT  # the body runs in a subshell (piped to tee), which does not inherit traps
  trap 'exit 143' TERM INT
  git -C "$CODE" rev-parse HEAD > "$OUT/code_commit.txt" 2>/dev/null
  echo "temporary files in $CYCLE_TMP"
  need=$(python "$CODE/scripts/disk_budget.py" estimate --samples "$TSV" ${DISK_RESERVE_SCALE:+--scale "$DISK_RESERVE_SCALE"}) || { echo "CHUNK_GATE_EXIT=3 (disk estimate)"; exit 3; }
  python "$CODE/scripts/disk_budget.py" reserve --ledger "$DISK_LEDGER" --chunk "$NAME" --bytes "$need" \
    --budget "$DISK_BUDGET" ${KEPT_CAP:+--kept-cap "$KEPT_CAP"} --failed-dir "$KEEP_FAILED_DIR" \
    || { echo "CHUNK_GATE_EXIT=3 (disk budget)"; exit 3; }
  sample_disk & SAMPLER=$!
  python "$CODE/scripts/run_pipeline.py" --metadata "$TSV" --fastq-dir "$OUT/sra_downloads" --ref-dir "$OUT/reference_genomes" \
    --align-dir "$OUT/alignments" --steps download
  if [ -f "$OUT/sra_downloads/download_status.tsv" ]; then
    need=$(python "$CODE/scripts/disk_budget.py" estimate --samples "$OUT/sra_downloads/download_status.tsv" \
      ${DISK_RESERVE_SCALE:+--scale "$DISK_RESERVE_SCALE"}) &&
      python "$CODE/scripts/disk_budget.py" topup --ledger "$DISK_LEDGER" --chunk "$NAME" --bytes "$need" --budget "$DISK_BUDGET"
  fi
  steps "$TSV" "$SORT_MEM" "$PAR"
  gate
  GATE=$?  # taken here: after the if below, $? would be the if's own status (0 when no retry ran)
  if [ $GATE -ne 0 ] && awk -F'\t' 'NR>1 && $2=="failed" && $5=="yes"' "$OUT/sample_status.tsv" | grep -q .; then
    awk -F'\t' 'NR==FNR{if($2=="failed" && $5=="yes") retry[$1]=1; next} FNR==1 || retry[$1]' \
      "$OUT/sample_status.tsv" "$TSV" > "$OUT/memory_retry.tsv"
    echo "memory retry: $(($(wc -l < "$OUT/memory_retry.tsv") - 1)) samples"
    big=$(( ${SORT_MEM%G} * 4 ))G
    steps "$OUT/memory_retry.tsv" "$big" "$(( PAR > 1 ? PAR / 2 : 1 ))"
    gate
    GATE=$?
  fi
  python "$CODE/scripts/delete_sample_reads.py" --sample-list "$TSV" --slice-dir "$OUT/evidence_slices" \
    --fastq-dir "$OUT/sra_downloads" --align-dir "$OUT/alignments" --circle-dir "$OUT/circle_output" \
    --partial-dir "$OUT/partial_circle_output" --status "$OUT/sample_status.tsv" \
    --keep-failed-dir "$KEEP_FAILED_DIR" --keep-failed-n "${KEEP_FAILED_N:-5}"
  # The reference cache goes with the chunk; resolve_status.tsv names the accessions
  find "$OUT/reference_genomes" -type f \( -name '*.mmi' -o -name '*_genomic.fna' -o -name '*_genomic.fna.fai' \) -delete
  kill "$SAMPLER" 2>/dev/null; SAMPLER=""
  python "$CODE/scripts/disk_budget.py" release --ledger "$DISK_LEDGER" --chunk "$NAME" \
    --kept-bytes "$(du -sb "$OUT" | cut -f1)"
  echo "CHUNK_GATE_EXIT=$GATE"
  exit $GATE
} 2>&1 | tee -a "$LOG"
exit "${PIPESTATUS[0]}"
