"""Command-line interface.

    python -m bioseq gc examples/sample.fasta
    python -m bioseq orfs examples/sample.fasta --min-aa 20
    python -m bioseq align ATGCATGC ATGGATGC --local
"""

import argparse
import sys

from .io import read_fasta
from .sequence import find_orfs, gc_content
from .alignment import needleman_wunsch, smith_waterman


def main(argv=None):
    parser = argparse.ArgumentParser(prog="bioseq", description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    p_gc = sub.add_parser("gc", help="GC content of each record in a FASTA file")
    p_gc.add_argument("fasta")

    p_orf = sub.add_parser("orfs", help="find open reading frames")
    p_orf.add_argument("fasta")
    p_orf.add_argument("--min-aa", type=int, default=10)
    p_orf.add_argument("--one-strand", action="store_true")

    p_aln = sub.add_parser("align", help="align two sequences")
    p_aln.add_argument("seq_a")
    p_aln.add_argument("seq_b")
    p_aln.add_argument("--local", action="store_true", help="Smith-Waterman instead of Needleman-Wunsch")

    args = parser.parse_args(argv)

    if args.command == "gc":
        for rec in read_fasta(args.fasta):
            print(f"{rec.id}\t{len(rec)}\t{gc_content(rec.seq):.4f}")
    elif args.command == "orfs":
        for rec in read_fasta(args.fasta):
            for orf in find_orfs(rec.seq, min_aa=args.min_aa, both_strands=not args.one_strand):
                print(f"{rec.id}\t{orf['strand']}\t{orf['start']}\t{orf['end']}\t"
                      f"{orf['length_aa']}\t{orf['protein']}")
    elif args.command == "align":
        fn = smith_waterman if args.local else needleman_wunsch
        print(fn(args.seq_a, args.seq_b))
    return 0


if __name__ == "__main__":
    sys.exit(main())
