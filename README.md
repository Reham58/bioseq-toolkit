# bioseq-toolkit

A small, tested Python toolkit for DNA sequence analysis, written from first
principles using only the standard library.

Every algorithm here exists in Biopython. The point of writing them again is
to understand them: the dynamic programming tables in `alignment.py` are
written out rather than called, and the reading-frame logic in `find_orfs`
handles nested start codons explicitly instead of hiding the decision.

**61 tests and 7 doctests, all passing. No dependencies outside the standard library.**

## Install

```bash
git clone https://github.com/Reham58/bioseq-toolkit.git
cd bioseq-toolkit
python -m pytest tests/ -q          # run the test suite
```

## Use

```python
from bioseq import (
    reverse_complement, gc_content, translate, find_orfs,
    kmer_counts, needleman_wunsch, smith_waterman, read_fasta,
)

reverse_complement("ATGC")        # 'GCAT'
gc_content("GGCCAATT")            # 0.5
translate("ATGGCCTAA")            # 'MA*'
kmer_counts("ATGATG", k=3)        # Counter({'ATG': 2, 'TGA': 1, 'GAT': 1})

orfs = find_orfs(sequence, min_aa=50)
orfs[0]["protein"]                # longest first

print(needleman_wunsch("GATTACA", "GCATGCU"))
# GATTACA
# |  | |
# GCATGCU
# score=-1  identity=42.9%

aln = smith_waterman("AAAGGGTTTAAA", "CCCGGGTTTCCC")
aln.seq_a, aln.start_a            # ('GGGTTT', 3)

records = read_fasta("examples/sample.fasta")
```

## What is in it

| Module | Contents |
|---|---|
| `bioseq/sequence.py` | Validation, reverse complement, GC content, transcription, translation, ORF detection, k-mer counting and frequencies, and a `DNASequence` class |
| `bioseq/alignment.py` | Needleman–Wunsch global alignment and Smith–Waterman local alignment, with an `Alignment` result object reporting score, identity and start positions |
| `bioseq/io.py` | FASTA parsing as a generator, reading and writing |

## Decisions worth noting

These are the places where a reasonable person could have chosen otherwise.

**N is excluded from the GC denominator, not counted against it.** An unknown
base is not evidence of either outcome, so `gc_content("GCATNN")` is 0.5 rather
than 0.33.

**A codon containing N translates to `X`.** The amino acid is unknown rather
than absent, and silently dropping it would shift the reading frame.

**`find_orfs` skips past an ORF once found.** Nested in-frame ATG codons share
the same stop codon, so reporting each of them would return the same ORF
several times at different start positions.

**Validation happens once, at the edge.** `validate_dna` is called on entry and
the rest of the module assumes clean input, rather than each function
re-checking.

**The two alignment algorithms are written out separately** rather than sharing
a parameterised core. They differ in only three places — whether the first row
and column are penalised, whether a cell may fall below zero, and where the
traceback begins — and writing them apart makes that difference readable.

## Testing

```bash
python -m pytest tests/ -q                 # 61 tests
python -m pytest --doctest-modules bioseq/ # 7 doctests
```

The suite covers the ordinary cases, the boundaries (empty sequences, `k`
larger than the sequence, ORFs with no stop codon, sequence data before the
first FASTA header) and the invariants — that reverse complement is its own
inverse, that k-mer frequencies sum to one, that a global alignment preserves
every residue of both inputs, and that a FASTA round trip returns what went in.

## Scope

This is a learning implementation, not a replacement for Biopython. It handles
DNA rather than RNA or protein input, uses the standard genetic code only, and
the alignment functions use linear rather than affine gap penalties, so they
are not appropriate for long or divergent sequences.

## Author

Reham Vadhooth — Pharm.D, MSc Genomic Medicine (Distinction, University of
Manchester). Built while moving from statistical genetics into sequence
modelling.

## Licence

MIT.
