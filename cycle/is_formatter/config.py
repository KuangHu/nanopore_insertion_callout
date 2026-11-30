"""Default configuration for IS element formatting / flanking extraction."""

DEFAULT_FORMATTER_OUTPUT_DIR = "data/is_formatter_output"
DEFAULT_FLANK_SIZE = 80            # bp, matches ISExtractor default
DEFAULT_MIN_READS_FOR_ASSEMBLY = 3
# seconds for each assembly, polishing or alignment step of one element. Fixed and generous, so a result
# does not depend on the node's load: at 120 s, steps timed out on busy nodes (6-8 chunks per node). At
# 900 s no step timed out in the f3b6dae final round on lr7, where the slowest sample took 218 s for all
# 55 of its records. Every timeout is written into the record's fallbacks ("... timed out after N s").
DEFAULT_ASSEMBLY_TIMEOUT = 3600
DEFAULT_MIN_ENTROPY = 1.7         # bits/base; filters homopolymers, tandem repeats
MAX_END_CLIP = 20                 # bases of the called consensus that may stay unaligned at each end
MAX_FALLBACK_READS = 50           # reads tried, longest first, when the local assembly gives no contig
# A record is built from at most this many of its reads, those with the lowest name hash (md5). The
# evidence slice keeps exactly these (element_read_ids), so a rerun from the slice uses the same reads.
MAX_ELEMENT_READS = 50
# assembly_method of a record whose sequence is one raw read: nothing assembled or polished it. The ORF,
# guide and clustering steps can leave these records out (--skip-raw-reads).
RAW_READ_METHOD = "longest_read"
POLISH_ROUNDS = 3                 # racon rounds on the backbone read
POLISH_PAD = 500                  # bases kept on each side of the element in the backbone
# Two records of a sample are copies of one element at this identity (by platform; the
# nanopore value allows for the errors left after polishing)...
COPY_MIN_IDENTITY = {"OXFORD_NANOPORE": 0.93, "PACBIO_SMRT": 0.95}
COPY_MIN_COVERAGE = 0.90          # ...over this fraction of both sequences
MAX_OVERHANG = 50                 # unaligned bases allowed where a polishing read leaves the backbone
# A record whose sequence covers this share of itself on reference stretches that reach within
# LOCAL_COPY_WINDOW bp of its site sits beside its own copy: a tandem duplication or array, whose
# junction and read-through reads look like circle reads. Copies further away are other
# insertions of the element (on the benchmark, copies 3-20 kb away flagged 100 real insertions).
LOCAL_COPY_MIN_COVERAGE = 0.5
LOCAL_COPY_WINDOW = 100
