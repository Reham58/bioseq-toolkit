"""bioseq-toolkit: a small, tested toolkit for DNA sequence analysis."""

from .sequence import (
    DNASequence, reverse_complement, gc_content, transcribe, translate,
    find_orfs, kmer_counts, kmer_frequencies, validate_dna,
)
from .alignment import Alignment, needleman_wunsch, smith_waterman
from .io import parse_fasta, read_fasta, write_fasta

__version__ = "1.0.0"

__all__ = [
    "DNASequence", "reverse_complement", "gc_content", "transcribe",
    "translate", "find_orfs", "kmer_counts", "kmer_frequencies",
    "validate_dna", "Alignment", "needleman_wunsch", "smith_waterman",
    "parse_fasta", "read_fasta", "write_fasta", "__version__",
]
