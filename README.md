# bioseq-toolkit

Every function in here already exists in Biopython. I wrote them again because calling `translate` and knowing what it does are two different things: the genetic code sits in this repository as a table I typed out rather than a library I imported, the reverse complement is a character translation followed by a reversal rather than a method call, and `count_kmers` is a sliding window I can read in six lines.

It is not only an exercise. The k-mer counter is the feature baseline in [dna-regulatory-cnn](https://github.com/Reham58/dna-regulatory-cnn), where counted 4-mers reach AUROC 0.8984 on the held-out test set - the number the convolutional network there had to beat, and did, at 0.9662.

## What it does

| Function | What it returns |
| --- | --- |
| `_validate` *(internal)* | the sequence, or a `ValueError` naming the characters that are not A, C, G or T. The leading underscore marks it private; it is listed because every function below calls it first and its behaviour is the package's main design decision |
| `gc_content` | the fraction of G and C, and 0.0 for an empty sequence |
| `reverse_complement` | the other strand, read 5' to 3' |
| `transcribe` | DNA as mRNA |
| `translate` | protein under the standard genetic code, stopping at the first in-frame stop codon |
| `read_fasta` | a FASTA file as `{id: sequence}` |
| `count_kmers` | every overlapping substring of length k, counted |

Nothing beyond the Python standard library.

`bioseq/sequence.py` wraps those functions in a small class hierarchy - a `Sequence` base class with `DNA` and `Protein` subclasses:

```python
from bioseq.sequence import DNA

d = DNA("ATGGCCTAA", name="demo")
len(d)                       # 9
d.gc()                       # 0.444...
d.to_rna()                   # 'AUGGCCUAA'
repr(d)                      # "DNA('demo', 9 nt)"

d.revcomp()                  # DNA('demo_rc', 9 nt)   - a DNA, not a string
d.to_protein()               # Protein('demo_prot', 2 aa)
d.revcomp().to_protein()     # Protein('demo_rc_prot', 3 aa)  - 'LGH'
d.to_protein().molecular_weight()   # 220.28
```

The point of the subclasses is that methods return the right type rather than a bare string, so they chain: `d.revcomp().to_protein()` instead of `Protein(translate(reverse_complement(d)))`. Derived objects carry a derived name, so after three operations it is still clear what the thing came from.

Three choices worth stating rather than leaving to be discovered. Construction does not validate - `DNA("XYZ")` builds, and the error arrives from the core validator the moment a method needs it, which keeps the check in one place. Equality compares content, so a `DNA` and a `Protein` holding the same string are equal; against anything that is not a `Sequence` it returns `NotImplemented` rather than `False`, so comparing with an integer still gives `False` while a class that knows how to compare itself to one of these still gets asked. And `__hash__` is defined alongside `__eq__`, because defining `__eq__` alone sets `__hash__` to `None` and makes every instance unusable in a set or as a dict key.

The unit in the representation comes from a class attribute rather than being hardcoded, so `DNA` reports `nt`, `Protein` reports `aa`, and a bare `Sequence` reports `residues` instead of claiming a peptide is nucleotides.

`Protein.molecular_weight` uses free amino acid masses less one water per peptide bond. An empty protein - which is what a sequence of nothing but a stop codon translates to - returns 0.0 rather than the 18.02 the formula gives on its own, and any residue outside the twenty raises.

## Install

```bash
git clone https://github.com/Reham58/bioseq-toolkit.git
cd bioseq-toolkit
```

For the pinned environment:

```bash
conda env create -f environment.yml
conda activate bioseq-toolkit
```

## Use

Every line below was run against the code as it stands, and shows what came back.

```python
from bioseq.core import (gc_content, reverse_complement, transcribe,
                         translate, read_fasta, count_kmers)

gc_content("GGCC")                   # 1.0
gc_content("ATGGCCTAA")              # 0.444...
reverse_complement("ATGC")           # 'GCAT'
transcribe("ATGC")                   # 'AUGC'
translate("ATGGCCTAA")               # 'MA'  - stops at TAA
count_kmers("AAGA", 2)               # {'AA': 1, 'AG': 1, 'GA': 1}

read_fasta("data/sequence.fasta")    # {'NM_000546.6': 'CTCAAAAGTCTA...'}  2,512 bases
read_fasta("data/two_records.fasta") # {'seq1': ..., 'seq2': ...}  120 and 60 bases
```

Bad input raises rather than returning something plausible:

```python
gc_content("ATGX")      # ValueError: Not a DNA sequence: unexpected characters ['X']
count_kmers("ATGC", 0)  # ValueError: k must be at least 1
```

That second behaviour is the point of the first. `AUGC` is RNA and looks like a sequence, so without validation it would return a GC content rather than an error, and the mistake would travel.

## Data

`data/README.md` carries the provenance of both files. `sequence.fasta` is NCBI RefSeq NM_000546.6 at 2,512 bp; `two_records.fasta` is randomly generated and its headers say so rather than leaving anyone to guess.

## What it will not do

These are decisions rather than gaps.

- **DNA only.** Anything outside A, C, G, T raises, and that includes the `N` used for unsequenced regions in reference genomes. It is a real constraint rather than a theoretical one: scoring the dna-regulatory-cnn test set hit a single `N` in 9,034 sequences and `count_kmers` stopped, which needed a local counter in that project rather than a looser validator here.
- **`translate` reads from position 0** and does not look for a start codon. It stops at the first in-frame stop and drops a trailing partial codon.
- **The standard genetic code only.** Mitochondrial and alternative codes are not implemented.
- **`read_fasta` holds the whole file in memory** as a dictionary, which is fine for the two files here and wrong for a genome.

## Tests

Forty, in `tests/test_core.py` and `tests/test_sequence.py`, all passing:

```bash
python -m pytest -v
# 40 passed in 0.32s
```

`python -m pytest` rather than bare `pytest` - the `-m` form puts the working directory on the import path, which is what makes `from bioseq.core import ...` resolve.

Twelve cover the arithmetic: known answers for each function, plus two that check a rule instead of a value. `reverse_complement` applied twice must return the original sequence, which catches a reverse that forgot to complement for every input rather than for one hand-picked string, and `gc_content("ggcc")` must equal `gc_content("GGCC")`, which tests case handling without my having to know the answer.

Two cover the FASTA reader against the files in `data/`. One asserts both records come back from `two_records.fasta` at 120 and 60 bases, because dropping the final record is exactly what happens when the save after the loop is missing. The other reads the real TP53 record and asserts 2,512 bases, because FASTA wraps sequence across lines and a reader that returns only the last line returns it without complaining.

Three cover bad input, and they are the reason `test_core.py` is worth opening. `gc_content("ATBX")` and `count_kmers("ACGT", 0)` must raise. So must `gc_content("AUGC")` - and that is the best test here, because `AUGC` contains no obviously wrong character and looks like a sequence. It is RNA. Without validation it returns a GC content rather than an error, and the mistake travels.

Twenty-three more cover the classes: that `revcomp` returns a `DNA` rather than a string, that methods chain, that `Protein` overrides the representation to read in amino acids rather than nucleotides, that the molecular weight subtracts one water per peptide bond and none for a single residue, and that both validation paths raise.

## Status

Nothing is ticked until it is written and run.

- [x] Core sequence functions: validation, GC content, reverse complement, transcription, translation
- [x] FASTA reader
- [x] k-mer counting
- [x] Test suite: 40 tests, `tests/test_core.py` and `tests/test_sequence.py`
- [x] Sequence base class with DNA and Protein subclasses
- [ ] ORF detection
- [ ] Needleman-Wunsch global alignment
- [ ] Smith-Waterman local alignment
- [ ] Command line interface
- [ ] v1.0

## License

MIT
