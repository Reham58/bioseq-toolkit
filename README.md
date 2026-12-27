# bioseq-toolkit

Sequence analysis written from first principles in pure Python: validation, composition, transcription, translation, FASTA reading and k-mer counting. No Biopython, no external dependencies.

## Why build what already exists

Every function here exists in Biopython. The point is to understand what those functions do rather than to replace them. Each one is written out explicitly - the genetic code as a table, the reverse complement as a translation and a reversal, the k-mer counter as a sliding window - so the behaviour is visible rather than delegated.

The k-mer counter is used as the feature baseline in [dna-regulatory-cnn](https://github.com/Reham58/dna-regulatory-cnn), where counted 4-mers reach AUROC 0.899 on promoter classification. That is the bar the convolutional network there has to clear.

## What it does today

- `_validate` - rejects anything that is not A, C, G or T, naming the offending characters
- `gc_content` - fraction of G and C, 0.0 for an empty sequence
- `reverse_complement` - the other strand, read 5' to 3'
- `transcribe` - DNA to mRNA
- `translate` - DNA to protein with the standard genetic code, stopping at the first in-frame stop codon
- `read_fasta` - a FASTA file to `{id: sequence}`
- `count_kmers` - every overlapping substring of length k, counted

## Status

Built one piece at a time. Nothing is ticked until it is written and verified.

- [x] Core sequence functions: validation, GC content, reverse complement, transcription, translation
- [x] FASTA reader
- [x] k-mer counting
- [ ] Test suite
- [ ] Sequence base class with DNA and Protein subclasses
- [ ] ORF detection
- [ ] Needleman-Wunsch global alignment
- [ ] Smith-Waterman local alignment
- [ ] Command line interface
- [ ] v1.0

Everything below the third tick is planned and not yet written. The usage examples in this README cover only what exists.

## Install

```bash
git clone https://github.com/Reham58/bioseq-toolkit.git
cd bioseq-toolkit
```

No dependencies beyond the Python standard library.

For a pinned environment matching the other projects in this series:

```bash
conda env create -f environment.yml
conda activate bioseq-toolkit
```

## Use

Every line below was run against the current code and shows its real output.

```python
from bioseq.core import (gc_content, reverse_complement, transcribe,
                         translate, read_fasta, count_kmers)

gc_content("GGCC")                  # 1.0
gc_content("ATGGCCTAA")             # 0.444...
reverse_complement("ATGC")          # 'GCAT'
transcribe("ATGC")                  # 'AUGC'
translate("ATGGCCTAA")              # 'MA'   - stops at TAA
count_kmers("AAGA", 2)              # {'AA': 1, 'AG': 1, 'GA': 1}

read_fasta("data/sequence.fasta")   # {'NM_000546.6': 'CTCAAAAGTCTA...'}  2512 bases
read_fasta("data/two_records.fasta")# {'seq1': ..., 'seq2': ...}  120 and 60 bases
```

Invalid input raises rather than returning a wrong answer quietly:

```python
gc_content("ATGX")      # ValueError: Not a DNA sequence: unexpected characters ['X']
count_kmers("ATGC", 0)  # ValueError: k must be at least 1
```

## Data

`data/README.md` records the provenance of both files: `sequence.fasta` is NCBI RefSeq NM_000546.6, 2,512 bp; `two_records.fasta` is randomly generated and its headers say so.

## Scope and limitations

Stated plainly because they are design decisions, not oversights:

- DNA only. Input containing anything but A, C, G, T raises `ValueError` - including the `N` used for unsequenced regions in reference genomes, so `reverse_complement` cannot be applied to raw assembly sequence without handling that first.
- `translate` reads from position 0 and does not search for a start codon. It stops at the first in-frame stop codon, and a trailing partial codon is dropped.
- The standard genetic code only. Mitochondrial and alternative codes are not implemented.
- `read_fasta` holds the whole file in memory as a dictionary, which is fine for the files here and not for a genome.

## Tests

There are none yet. `tests/` is empty and the test suite is the next thing to be written - see the Status list above.

Behaviour is currently checked with a local script that exercises all seven functions, including both error cases, but that is not a substitute and is not committed.

## Licence

MIT
