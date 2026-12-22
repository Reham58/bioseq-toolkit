"""Backwards-compatible alias for bioseq.core.

The module was called sequence.py in the first version of this package.
It is kept so that `from bioseq.sequence import ...` still resolves;
bioseq.core is the module to import from in new code.
"""

from .core import *          # noqa: F401,F403
from .core import (          # noqa: F401
    CODON_TABLE, STOP, DNA, DNASequence, count_kmers, find_orfs,
    gc_content, kmer_counts, kmer_frequencies, reverse_complement,
    transcribe, translate, validate_dna,
)
