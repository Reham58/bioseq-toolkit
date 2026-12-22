"""Short demonstration. Run from the repository root: python examples/demo.py"""

import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from bioseq import read_fasta, find_orfs, needleman_wunsch, smith_waterman

records = read_fasta("examples/sample.fasta")

for rec in records:
    print(f"{rec.id}: {len(rec)} bp, GC {rec.gc_content():.1%}")

print("\nORFs in seq1:")
for orf in find_orfs(records[0].seq, min_aa=5):
    print(f"  {orf['strand']} strand, {orf['start']}-{orf['end']}, "
          f"{orf['length_aa']} aa: {orf['protein'][:30]}")

print("\nGlobal alignment of the two sequences:")
print(needleman_wunsch(records[0].seq[:40], records[1].seq[:40]))

print("\nBest local match:")
print(smith_waterman(records[0].seq, records[1].seq))
