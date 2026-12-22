"""bioseq-toolkit: a small, tested toolkit for DNA sequence analysis.

Sequence functions live in bioseq.core, alignment in bioseq.align and
FASTA handling in bioseq.io. Everything below is also importable
straight from the package:

    from bioseq import gc_content, needleman_wunsch, read_fasta
"""

from .core import (
    DNA, DNASequence, reverse_complement, gc_content, transcribe, translate,
    find_orfs, kmer_counts, count_kmers, kmer_frequencies, validate_dna,
)
from .align import Alignment, needleman_wunsch, smith_waterman
from .io import parse_fasta, read_fasta, write_fasta

__version__ = "1.0.0"

__all__ = [
    "DNA", "DNASequence", "reverse_complement", "gc_content", "transcribe",
    "translate", "find_orfs", "kmer_counts", "count_kmers",
    "kmer_frequencies", "validate_dna", "Alignment", "needleman_wunsch",
    "smith_waterman", "parse_fasta", "read_fasta", "write_fasta",
    "__version__",
]
