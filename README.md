# bioseq-toolkit

Sequence analysis written from first principles in pure Python: composition, transcription, translation, k-mers, and global alignment. No Biopython, no external dependencies.

## Why build what already exists

Every function here exists in Biopython. The point is to understand what those functions do rather than to replace them - the alignment module implements Needleman-Wunsch with an explicit dynamic programming table and traceback, which is a different thing from calling pairwise2.

## What it does

- GC content, reverse complement, transcription, translation with the standard genetic code
- Overlapping k-mer counting, used as the feature baseline in https://github.com/Reham58/dna-regulatory-cnn
- A FASTA reader returning {accession: sequence}
- A Sequence base class with DNA and Protein subclasses
- Needleman-Wunsch global alignment with configurable match, mismatch and gap scores

## Status

Built one piece at a time. Nothing is ticked until it is written and tested.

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

## Install

```bash
git clone https://github.com/Reham58/bioseq-toolkit.git
cd bioseq-toolkit
python -m pytest -v
```

No dependencies beyond the Python standard library. pytest is needed only to run the tests.

For a pinned environment matching the other projects in this series:

```bash
conda env create -f environment.yml
conda activate bioseq-toolkit
python -m pytest -v
```

## Use

```python
from bioseq.sequence import DNA
from bioseq.align import needleman_wunsch

d = DNA("ATGGCCTAA", name="example")
d.gc()                 # 0.444
d.revcomp()            # TTAGGCCAT
str(d.to_protein())    # 'MA' (stops at TAA)
d.kmers(3)             # {'ATG': 1, 'TGG': 1, ...}

needleman_wunsch("ACGT", "AGT")
# (2, 'ACGT', 'A-GT')
```

## Scope and limitations

Stated plainly because they are design decisions, not oversights:

- DNA only; input containing anything but A, C, G, T raises ValueError.
- `translate` reads from position 0 and does not search for a start codon. It stops at the first in-frame stop codon.
- The standard genetic code only. Mitochondrial and alternative codes are not implemented.
- Needleman-Wunsch uses a linear gap penalty, not affine. Affine gaps (Gotoh's algorithm) are the natural next addition.
- Memory is O(nm), so very long sequences will not fit. Hirschberg's algorithm is the linear-space alternative.

## Tests

```bash
python -m pytest -v
```

Includes property-based checks - reverse-complementing twice returns the original; removing gaps from an alignment recovers both inputs - and tests that invalid input raises rather than returning a wrong answer quietly.

## Licence

MIT
