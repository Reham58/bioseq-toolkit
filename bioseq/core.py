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



CODON_TABLE = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}

def translate(seq):
    """DNA to protein, stopping at the first stop codon."""
    seq = _validate(seq)
    protein = []
    for i in range(0, len(seq) - len(seq) % 3, 3):
        aa = CODON_TABLE[seq[i:i+3]]
        if aa == "*":
            break
        protein.append(aa)
    return "".join(protein)



def read_fasta(path):
    """Read a FASTA file into {id: sequence}."""
    records, name, chunks = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.upper())
    if name is not None:
        records[name] = "".join(chunks)
    return records



def count_kmers(seq, k):
    """Every substring of length k, counted."""
    seq = _validate(seq)
    if k < 1:
        raise ValueError("k must be at least 1")
    counts = {}
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i+k]
        counts[kmer] = counts.get(kmer, 0) + 1
    return counts 


        