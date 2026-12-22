"""Pairwise sequence alignment, implemented from first principles.

Needleman-Wunsch (global) and Smith-Waterman (local) differ in three
places only: whether the first row and column are penalised, whether a
cell may fall below zero, and where the traceback starts. Both are
written out here rather than shared, so the difference is readable.
"""

from dataclasses import dataclass, field

GAP = "-"


@dataclass
class Alignment:
    """The result of aligning two sequences."""
    seq_a: str
    seq_b: str
    score: float
    start_a: int = 0
    start_b: int = 0
    _meta: dict = field(default_factory=dict)

    @property
    def identity(self):
        """Fraction of aligned columns where both sequences carry the same
        residue. Columns containing a gap count against identity."""
        if not self.seq_a:
            return 0.0
        matches = sum(1 for x, y in zip(self.seq_a, self.seq_b) if x == y and x != GAP)
        return matches / len(self.seq_a)

    def __iter__(self):
        """Unpack as (score, seq_a, seq_b).

        This is here so the tuple form documented in the project README --
        needleman_wunsch("ACGT", "AGT") -> (2, 'ACGT', 'A-GT') -- works as
        written, while the named attributes stay available for code that
        wants them.
        """
        return iter((self.score, self.seq_a, self.seq_b))

    def __str__(self):
        bars = "".join("|" if x == y and x != GAP else " "
                       for x, y in zip(self.seq_a, self.seq_b))
        return f"{self.seq_a}\n{bars}\n{self.seq_b}\nscore={self.score}  identity={self.identity:.1%}"


def _score(a, b, match, mismatch):
    return match if a == b else mismatch


def needleman_wunsch(a, b, match=1, mismatch=-1, gap=-1):
    """Global alignment. Aligns both sequences end to end.

    Returns an Alignment. Use when the two sequences are expected to be
    homologous over their whole length.

    >>> needleman_wunsch("GATTACA", "GCATGCU").score
    0
    >>> tuple(needleman_wunsch("ACGT", "AGT"))
    (2, 'ACGT', 'A-GT')
    """
    a, b = a.upper(), b.upper()
    n, m = len(a), len(b)

    # Score matrix. Row 0 and column 0 are initialised to accumulating gap
    # penalties: a global alignment must pay for leading gaps.
    F = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        F[i][0] = F[i - 1][0] + gap
    for j in range(1, m + 1):
        F[0][j] = F[0][j - 1] + gap

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            F[i][j] = max(
                F[i - 1][j - 1] + _score(a[i - 1], b[j - 1], match, mismatch),
                F[i - 1][j] + gap,
                F[i][j - 1] + gap,
            )

    # Traceback from the bottom-right corner: the whole of both sequences.
    out_a, out_b = [], []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0 and F[i][j] == F[i - 1][j - 1] + _score(a[i - 1], b[j - 1], match, mismatch):
            out_a.append(a[i - 1]); out_b.append(b[j - 1]); i -= 1; j -= 1
        elif i > 0 and F[i][j] == F[i - 1][j] + gap:
            out_a.append(a[i - 1]); out_b.append(GAP); i -= 1
        else:
            out_a.append(GAP); out_b.append(b[j - 1]); j -= 1

    return Alignment("".join(reversed(out_a)), "".join(reversed(out_b)), F[n][m])


def smith_waterman(a, b, match=2, mismatch=-1, gap=-2):
    """Local alignment. Finds the best-scoring subsequence pair.

    Returns an Alignment whose start_a and start_b give the 0-based offsets
    of the aligned region in the original sequences. Use when only part of
    the two sequences is expected to correspond.

    >>> aln = smith_waterman("AAAGGGTTTAAA", "CCCGGGTTTCCC")
    >>> aln.seq_a
    'GGGTTT'
    """
    a, b = a.upper(), b.upper()
    n, m = len(a), len(b)

    # No initialisation penalty, and no cell may go below zero: a local
    # alignment is free to begin anywhere.
    H = [[0] * (m + 1) for _ in range(n + 1)]
    best, best_pos = 0, (0, 0)

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            H[i][j] = max(
                0,
                H[i - 1][j - 1] + _score(a[i - 1], b[j - 1], match, mismatch),
                H[i - 1][j] + gap,
                H[i][j - 1] + gap,
            )
            if H[i][j] > best:
                best, best_pos = H[i][j], (i, j)

    # Traceback from the highest-scoring cell, stopping at the first zero.
    out_a, out_b = [], []
    i, j = best_pos
    while i > 0 and j > 0 and H[i][j] > 0:
        if H[i][j] == H[i - 1][j - 1] + _score(a[i - 1], b[j - 1], match, mismatch):
            out_a.append(a[i - 1]); out_b.append(b[j - 1]); i -= 1; j -= 1
        elif H[i][j] == H[i - 1][j] + gap:
            out_a.append(a[i - 1]); out_b.append(GAP); i -= 1
        else:
            out_a.append(GAP); out_b.append(b[j - 1]); j -= 1

    return Alignment("".join(reversed(out_a)), "".join(reversed(out_b)), best,
                     start_a=i, start_b=j)
