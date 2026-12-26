"""Core sequence functions for bioseq-toolkit."""

VALID_DNA = set("ACGT")

def _validate(seq):
    seq = seq.upper()
    bad = set(seq) - VALID_DNA
    if bad:
        raise ValueError(f"Not a DNA sequence: unexpected characters {sorted(bad)}")
    return seq


def gc_content(seq):
    """Fraction of G and C. Returns 0.0 for an empty sequence."""
    seq = _validate(seq)
    if not seq:
        return 0.0
    return (seq.count("G") + seq.count("C")) / len(seq)
	


def reverse_complement(seq):
    """The other strand, read 5' to 3' ."""
    seq = _validate(seq)
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]



def transcribe(seq):
    """DNA to mRNA: every T becomes U."""
    return _validate(seq).replace("T", "U")