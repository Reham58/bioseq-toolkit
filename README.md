# bioseq-toolkit

Every function in here already exists in Biopython. I wrote them again because calling `translate` and knowing what it does are two different things: the genetic code sits in this repository as a table I typed out rather than a library I imported, the reverse complement is a character translation followed by a reversal rather than a method call, and `count_kmers` is a sliding window I can read in six lines.

It is not only an exercise. The k-mer counter is the feature baseline in [dna-regulatory-cnn](https://github.com/Reham58/dna-regulatory-cnn), where counted 4-mers reach AUROC 0.8984 on the held-out test set - the number the convolutional network there had to beat, and did, at 0.9662.

## What it does

| Function | What it returns |
| --- | --- |
| `_validate` | the sequence, or a `ValueError` naming the characters that are not A, C, G or T |
| `gc_content` | the fraction of G and C, and 0.0 for an empty sequence |
| `reverse_complement` | the other strand, read 5' to 3' |
| `transcribe` | DNA as mRNA |
| `translate` | protein under the standard genetic code, stopping at the first in-frame stop codon |
| `read_fasta` | a FASTA file as `{id: sequence}` |
| `count_kmers` | every overlapping substring of length k, counted |

Nothing beyond the Python standard library.

## Install

```bash
git clone https://github.com/Reham58/bioseq-toolkit.git
cd bioseq-toolkit
```

For the pinned environment used across these four projects:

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

There are none yet, and the suite is the next thing I write - true on GitHub as well, since an empty directory is not something git records.

What exists instead is a local script that exercises all seven functions including both error paths, which is how the outputs above were checked. It is not a substitute and it is not committed.

## Status

Nothing is ticked until it is written and run.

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

## License

MIT
