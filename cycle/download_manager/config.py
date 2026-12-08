"""Default search queries and configuration for SRA downloads."""

# NCBI Entrez base URL
ENTREZ_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# Default SRA search query: bacterial nanopore WGS genomic reads
DEFAULT_SRA_QUERY = (
    '(("Bacteria"[Organism] OR bacteria[All Fields])'
    ' AND "Oxford Nanopore"[Platform]'
    ' AND "WGS"[Strategy]'
    ' AND "genomic"[Source])'
)

# Entrez DB
SRA_DB = "sra"

# Max records per Entrez request (NCBI hard limit is 10000)
BATCH_SIZE = 500

# Seconds between Entrez requests (NCBI asks for <=3 req/s without API key)
REQUEST_DELAY = 0.4

# Kingfisher download settings
DEFAULT_DOWNLOAD_DIR = "data/sra_downloads"
# NCBI's AWS bucket first: 4 nodes x 20 runs at once over aws-http downloaded 200 of 200 runs
# (2026-11-29), about 21 GB/h per run as on one node, the same .sra files prefetch gives (same size,
# schema and qualities; no SRA Lite). prefetch next. ENA last: from a Lawrencium node, ENA FTP
# refused or reset connections at 20 concurrent runs (pilot 2026-11-28, 0 of 99 complete) and has
# no FASTQ for some ERR runs.
DEFAULT_DOWNLOAD_METHODS = ["aws-http", "prefetch", "ena-ftp"]
# Every method kingfisher get takes. A sample table may give a run its own order in a download_methods
# column (comma-separated; the end-of-run retry starts with the method after the one that failed); a
# name not listed here fails that run at the download as invalid_methods, before anything is fetched.
KINGFISHER_METHODS = ("aws-http", "prefetch", "aws-cp", "gcp-cp", "ena-ascp", "ena-ftp")
# Methods that download the run's .sra file from NCBI. The .sra is checked (vdb-validate) and its
# FASTQ must hold exactly the bases sra-stat counts in that file for the reads written; the
# metadata's total_bases is only compared (bases_to_metadata). A mismatch is final: another
# method downloads the same file.
NCBI_METHODS = ("aws-http", "prefetch", "aws-cp", "gcp-cp")
# PacBio RS runs loaded from HDF5 keep subreads, adapters and a circular-consensus table in one
# file. fasterq-dump writes the consensus table (0.8-5% of the bases, 5 of 5 RS runs checked
# 2026-11-29) or, in a file without one, whole polymerase reads with the adapters inside. Their
# subreads are the biological reads of the SEQUENCE table that pass the filter (fastq-dump; its
# bases equalled sra-stat base_count_bio - base_count_bio_bad in 12 of 12 files).
PACBIO_HDF5_SCHEMA = "NCBI:SRA:PacBio:smrt:db"
SUBREAD_DUMP = "fastq-dump --table SEQUENCE --split-spot --skip-technical --read-filter pass -Z"
# fasterq-dump (kingfisher extract) fails on some valid files that fastq-dump reads: BAM-loaded
# Sequel IIe runs, rc 3 in produce_lookup_files with any thread count or split mode (stage 1,
# 2026-11-29). fastq-dump with fasterq-dump's default split and technical-read settings is then
# used; where both work, the two FASTQs are the same byte for byte (panel/v101/identity).
FASTQ_DUMP = "fastq-dump --split-3 --skip-technical"
# How each kind of FASTQ was written (download_status.tsv fastq_written -> the tool), for provenance
FASTQ_TOOLS = {
    "fasterq_dump": "kingfisher extract: fasterq-dump --threads <n>, then pigz",
    "fastq_dump": f"{FASTQ_DUMP}, then pigz (fasterq-dump failed)",
    "pacbio_subreads": f"{SUBREAD_DUMP} | pigz",
    "ena_fastq": "ENA FASTQ as downloaded",
}
DEFAULT_OUTPUT_FORMAT = "fastq.gz"
DEFAULT_DOWNLOAD_THREADS = 8
DEFAULT_EXTRACTION_THREADS = 8
# A run's download (one kingfisher get) and, separately, its conversion (the .sra checked and its FASTQ
# written) each stop at 3 h, or 30 min per Gb of the metadata's total_bases when that is more. A run
# stopped there is failed as download_time or conversion_time, its partial files are removed and no
# other method is tried; the chunk goes on. In the launch's first tranche fasterq-dump ran for over
# 5 hours on a 4.5 Gb run, while 9-16 Gb runs took 2.6-4.4 h from download start to checked FASTQ.
TRANSFER_TIME_FLOOR = 3 * 3600
TRANSFER_TIME_PER_GB = 30 * 60

# A run none of whose first LONG_READ_CHECK reads reaches MIN_LONG_READ bp holds short reads
# (some runs labelled nanopore or PacBio are Illumina reads), and is not used
MIN_LONG_READ = 1000
LONG_READ_CHECK = 20000
