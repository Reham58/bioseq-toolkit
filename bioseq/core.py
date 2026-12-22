"""Core DNA and protein sequence operations.

Everything here is implemented from first principles using only the
standard library, so the logic is visible rather than delegated.
"""

from collections import Counter

COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

STOP = "*"
START_CODON = "ATG"


def validate_dna(seq):
    """Return the sequence uppercased, or raise ValueError if it is not DNA.

    Validation happens once, at the edge, so the functions below can assume
    clean input instead of each re-checking it.
    """
    if not isinstance(seq, str):
        raise TypeError("sequence must be a string")
    seq = seq.strip().upper()
    bad = set(seq) - set(COMPLEMENT)
    if bad:
        raise ValueError(f"not a DNA sequence; unexpected characters: {sorted(bad)}")
    return seq


def reverse_complement(seq):
    """Return the reverse complement of a DNA sequence.

    >>> reverse_complement("ATGC")
    'GCAT'
    """
    seq = validate_dna(seq)
    return "".join(COMPLEMENT[base] for base in reversed(seq))


def gc_content(seq):
    """Return the fraction of G and C bases, ignoring N.

    N is excluded from the denominator rather than counted as a mismatch,
    because an unknown base is not evidence of either outcome.

    >>> round(gc_content("GGCCAATT"), 3)
    0.5
    """
    seq = validate_dna(seq)
    known = [b for b in seq if b != "N"]
    if not known:
        return 0.0
    return sum(1 for b in known if b in "GC") / len(known)


def transcribe(seq):
    """Return the mRNA sequence: DNA coding strand with T replaced by U.

    >>> transcribe("ATGC")
    'AUGC'
    """
    return validate_dna(seq).replace("T", "U")


def translate(seq, stop_at_stop=True):
    """Translate a DNA sequence into a protein, reading frame 1.

    Trailing bases that do not complete a codon are ignored. A codon
    containing N translates to 'X', since the amino acid is unknown
    rather than absent.

    >>> translate("ATGGCCTAA")
    'MA*'
    """
    seq = validate_dna(seq)
    protein = []
    for i in range(0, len(seq) - len(seq) % 3, 3):
        codon = seq[i:i + 3]
        residue = CODON_TABLE.get(codon, "X")
        protein.append(residue)
        if stop_at_stop and residue == STOP:
            break
    return "".join(protein)


def find_orfs(seq, min_aa=10, both_strands=True):
    """Find open reading frames: ATG through to an in-frame stop codon.

    Returns a list of dicts with strand, start, end, length in amino acids,
    and the translated protein. Coordinates are 0-based and given on the
    strand searched.

    min_aa filters out the very short ORFs that occur by chance in any
    sequence; 10 is a conventional floor rather than a biological one.
    """
    seq = validate_dna(seq)
    strands = [("+", seq)]
    if both_strands:
        strands.append(("-", reverse_complement(seq)))

    orfs = []
    for strand, s in strands:
        for frame in range(3):
            i = frame
            while i < len(s) - 2:
                if s[i:i + 3] == START_CODON:
                    protein = translate(s[i:], stop_at_stop=True)
                    if protein.endswith(STOP):
                        aa = len(protein) - 1
                        if aa >= min_aa:
                            orfs.append({
                                "strand": strand,
                                "start": i,
                                "end": i + len(protein) * 3,
                                "length_aa": aa,
                                "protein": protein[:-1],
                            })
                        # Skip past this ORF: nested in-frame ATGs give the
                        # same stop and would be reported repeatedly.
                        i += len(protein) * 3
                        continue
                i += 3
    return sorted(orfs, key=lambda o: o["length_aa"], reverse=True)


def kmer_counts(seq, k=3, step=1):
    """Count k-mers in a sequence.

    Used as the feature extractor by the dna-regulatory-cnn baseline, which
    is why it returns a Counter rather than a plain dict.

    >>> kmer_counts("ATGATG", k=3)["ATG"]
    2
    """
    seq = validate_dna(seq)
    if k < 1 or k > len(seq):
        raise ValueError(f"k must be between 1 and the sequence length ({len(seq)})")
    return Counter(seq[i:i + k] for i in range(0, len(seq) - k + 1, step))


def kmer_frequencies(seq, k=3):
    """k-mer counts normalised to sum to 1, so sequences of different
    lengths can be compared directly."""
    counts = kmer_counts(seq, k)
    total = sum(counts.values())
    return {kmer: n / total for kmer, n in counts.items()}


class DNASequence:
    """A DNA sequence with an identifier, wrapping the functions above.

    The functions are the interface; this class exists so a sequence read
    from a FASTA file carries its name with it.
    """

    def __init__(self, seq, identifier=None, description=""):
        self.seq = validate_dna(seq)
        self.id = identifier
        self.description = description

    def __len__(self):
        return len(self.seq)

    def __repr__(self):
        shown = self.seq if len(self.seq) <= 30 else self.seq[:27] + "..."
        return f"DNASequence({self.id!r}, {shown!r}, length={len(self)})"

    def __eq__(self, other):
        return isinstance(other, DNASequence) and self.seq == other.seq and self.id == other.id

    def reverse_complement(self):
        return DNASequence(reverse_complement(self.seq), self.id, self.description)

    def gc_content(self):
        return gc_content(self.seq)

    def transcribe(self):
        return transcribe(self.seq)

    def translate(self, **kw):
        return translate(self.seq, **kw)

    def find_orfs(self, **kw):
        return find_orfs(self.seq, **kw)

    def kmer_counts(self, k=3):
        return kmer_counts(self.seq, k)


# ---------------------------------------------------------------------
# Names used by the project plan and by the other repositories.
#
# dna-regulatory-cnn imports count_kmers from here for its k-mer feature
# baseline, and the project README documents a DNA class with short
# method names. Both are defined in terms of the implementations above
# rather than duplicating them, so there is one implementation of each
# algorithm and two sets of names pointing at it.
# ---------------------------------------------------------------------

count_kmers = kmer_counts


class DNA(DNASequence):
    """DNASequence with the short method names used in the README.

    Accepts name= as well as identifier= so that DNA("ATGC", name="x")
    works as documented.
    """

    def __init__(self, seq, identifier=None, description="", name=None):
        super().__init__(seq, identifier if identifier is not None else name,
                         description)

    @property
    def name(self):
        return self.id

    def gc(self):
        """GC content as a fraction."""
        return gc_content(self.seq)

    def revcomp(self):
        """Reverse complement, as a plain string."""
        return reverse_complement(self.seq)

    def to_protein(self, **kw):
        """Translation, as a plain string, without the stop symbol.

        translate() marks the stop codon with '*' because a caller
        inspecting a reading frame needs to know a stop was reached.
        to_protein() is the convenience form and returns the residues
        only, so DNA("ATGGCCTAA").to_protein() is 'MA', not 'MA*'.
        """
        return translate(self.seq, **kw).rstrip(STOP)

    def kmers(self, k=3):
        """Overlapping k-mer counts."""
        return kmer_counts(self.seq, k)
