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
DEFAULT_OUTPUT_FORMAT = "fastq.gz"
DEFAULT_DOWNLOAD_THREADS = 8
DEFAULT_EXTRACTION_THREADS = 8

# A run none of whose first LONG_READ_CHECK reads reaches MIN_LONG_READ bp holds short reads
# (some runs labelled nanopore or PacBio are Illumina reads), and is not used
MIN_LONG_READ = 1000
LONG_READ_CHECK = 20000
