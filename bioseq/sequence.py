"""The Sequence class and its DNA / Protein subclasses."""

from bioseq.core import (gc_content, reverse_complement, transcribe,
                         translate, count_kmers)


class Sequence:
    """Anything with an identifier and a string of residues."""

    def __init__(self, seq, name="unnamed"):
        self.seq = seq.upper()
        self.name = name

    def __len__(self):
        return len(self.seq)

    def __str__(self):
        return self.seq

    def __repr__(self):
        return f"{self.__class__.__name__}({self.name!r}, {len(self)} nt)"

    def __eq__(self, other):
        """Equality is by content, so a DNA and a Protein holding the same
        string compare equal. The isinstance guard is there so that comparing
        against an integer returns False rather than raising."""
        return isinstance(other, Sequence) and self.seq == other.seq

    def __hash__(self):
        """Defining __eq__ sets __hash__ to None, which makes instances
        unusable in sets and as dict keys. Hashing on the same value __eq__
        compares keeps the two consistent."""
        return hash(self.seq)


class DNA(Sequence):

    def gc(self):
        return gc_content(self.seq)

    def revcomp(self):
        return DNA(reverse_complement(self.seq), name=self.name + "_rc")

    def to_rna(self):
        return transcribe(self.seq)

    def to_protein(self):
        return Protein(translate(self.seq), name=self.name + "_prot")

    def kmers(self, k):
        return count_kmers(self.seq, k)


class Protein(Sequence):

    def __repr__(self):
        return f"Protein({self.name!r}, {len(self)} aa)"

    def molecular_weight(self):
        """Average molecular weight in daltons, from free amino acid masses
        less one water per peptide bond."""
        w = {'A':89.1,'R':174.2,'N':132.1,'D':133.1,'C':121.2,'E':147.1,
             'Q':146.2,'G':75.1,'H':155.2,'I':131.2,'L':131.2,'K':146.2,
             'M':149.2,'F':165.2,'P':115.1,'S':105.1,'T':119.1,'W':204.2,
             'Y':181.2,'V':117.1}
        if not self.seq:
            return 0.0
        unknown = sorted(set(self.seq) - set(w))
        if unknown:
            raise ValueError(f"Not a protein sequence: unexpected residues {unknown}")
        return round(sum(w[a] for a in self.seq) - 18.02 * (len(self.seq) - 1), 2)
