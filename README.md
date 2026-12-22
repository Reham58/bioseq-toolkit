# bioseq-toolkit

A small, tested Python toolkit for DNA sequence analysis, written from first
principles using only the standard library.

Every algorithm here exists in Biopython. The point of writing them again is
to understand them: the dynamic programming tables in `align.py` are written
out rather than called, and the reading-frame logic in `find_orfs` handles
nested start codons explicitly instead of hiding the decision.

**76 tests and 7 doctests, all passing. No dependencies outside the standard library.**

## Install

```bash
git clone https://github.com/Reham58/bioseq-toolkit.git
cd bioseq-toolkit
python -m pytest tests/ -q          # run the test suite
```

## Use

```python
from bioseq.core import (
    gc_content, reverse_complement, transcribe, translate,
    count_kmers, find_orfs, DNA,
)
from bioseq.align import needleman_wunsch, smith_waterman
from bioseq.io import read_fasta

gc_content("GGCCAATT")            # 0.5
reverse_complement("ATGC")        # 'GCAT'
translate("ATGGCCTAA")            # 'MA*'  — the stop is marked
count_kmers("ATGATG", k=3)        # Counter({'ATG': 2, 'TGA': 1, 'GAT': 1})
```

Or through the `DNA` class, when a sequence should carry its name with it:

```python
d = DNA("ATGGCCTAA", name="example")
d.gc()                            # 0.444
d.revcomp()                       # 'TTAGGCCAT'
d.to_protein()                    # 'MA'    — residues only
d.kmers(3)                        # Counter({'ATG': 1, 'TGG': 1, ...})
```

Alignment returns an object that also unpacks as a tuple:

```python
needleman_wunsch("ACGT", "AGT")
# (2, 'ACGT', 'A-GT')

print(needleman_wunsch("GATTACA", "GCATGCU"))
# G-ATTACA
# | | | |
# GCA-TGCU
# score=0  identity=50.0%

aln = smith_waterman("AAAGGGTTTAAA", "CCCGGGTTTCCC")
aln.seq_a, aln.start_a            # ('GGGTTT', 3)

records = read_fasta("examples/sample.fasta")
```

## Command line

```bash
$ python -m bioseq.cli gc ATGC
0.5000

$ python -m bioseq.cli revcomp ATGC
GCAT

$ python -m bioseq.cli translate ATGGCCTAA
MA

$ python -m bioseq.cli align ACGT AGT
score 2
ACGT
A-GT

$ python -m bioseq.cli fasta examples/sample.fasta
seq1 120 bp GC 0.508
seq2 48 bp GC 0.875
```

The `fasta` sub-command is the one worth having: it summarises every record in
a file without writing a script, which is what makes this a tool rather than a
wrapper. `orfs` is also available, and `--help` lists them all.

## What is in it

| Module | Contents |
|---|---|
| `bioseq/core.py` | Validation, reverse complement, GC content, transcription, translation, ORF detection, k-mer counting and frequencies, and the `DNASequence` / `DNA` classes |
| `bioseq/align.py` | Needleman–Wunsch global alignment and Smith–Waterman local alignment, with an `Alignment` result reporting score, identity and start positions |
| `bioseq/io.py` | FASTA parsing as a generator, reading and writing |
| `bioseq/cli.py` | The command line interface above |

`bioseq.sequence` and `bioseq.alignment` remain as aliases for `bioseq.core`
and `bioseq.align`, so earlier imports still resolve.

## Used by

The k-mer counter here is the feature baseline that
[dna-regulatory-cnn](https://github.com/Reham58/dna-regulatory-cnn) measures
its convolutional network against — a CNN that cannot beat counted 6-mers has
not learned anything a lookup table could not do.

## Decisions worth noting

These are the places where a reasonable person could have chosen otherwise.

**N is excluded from the GC denominator, not counted against it.** An unknown
base is not evidence of either outcome, so `gc_content("GCATNN")` is 0.5 rather
than 0.33.

**A codon containing N translates to `X`.** The amino acid is unknown rather
than absent, and silently dropping it would shift the reading frame.

**`translate` marks the stop, `to_protein` does not.** A caller inspecting a
reading frame needs to know a stop was reached, so `translate` returns `'MA*'`.
`DNA.to_protein` is the convenience form and returns `'MA'`.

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
python -m pytest tests/ -q                 # 76 tests
python -m pytest --doctest-modules bioseq/ # 7 doctests
```

The suite covers the ordinary cases, the boundaries (empty sequences, `k`
larger than the sequence, ORFs with no stop codon, sequence data before the
first FASTA header) and the invariants — that reverse complement is its own
inverse, that k-mer frequencies sum to one, that a global alignment preserves
every residue of both inputs, and that a FASTA round trip returns what went in.

`tests/test_plan_compat.py` additionally pins the module paths, method names
and printed output that other repositories depend on, so renaming one of them
fails here rather than in a notebook somewhere else.

## Scope and limitations

Stated plainly because they are design decisions, not oversights.

- DNA only. Input containing anything but A, C, G, T and N raises `ValueError`.
- `translate` reads from position 0 and does not search for a start codon.
- The standard genetic code only. Mitochondrial and alternative codes are not
  implemented.
- Needleman–Wunsch uses a linear gap penalty, not affine. Affine gaps
  (Gotoh's algorithm) are the natural next addition.
- Memory is O(nm), so very long sequences will not fit. Hirschberg's algorithm
  is the linear-space alternative.

## Author

Reham Vadhooth — Pharm.D, MSc Genomic Medicine (Distinction, University of
Manchester). Built while moving from statistical genetics into sequence
modelling.

## Licence

MIT.
