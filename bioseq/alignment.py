"""Backwards-compatible alias for bioseq.align.

The module was called alignment.py in the first version of this package.
It is kept so that `from bioseq.alignment import ...` still resolves;
bioseq.align is the module to import from in new code.
"""

from .align import Alignment, GAP, needleman_wunsch, smith_waterman  # noqa: F401
