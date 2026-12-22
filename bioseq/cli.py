"""Command line interface.

The sub-commands and their output formats are fixed by the project
plan, so that the examples printed in the README are the examples the
tool actually prints:

    $ python -m bioseq.cli gc ATGC
    0.5000
    $ python -m bioseq.cli revcomp ATGC
    GCAT
    $ python -m bioseq.cli translate ATGGCCTAA
    MA
    $ python -m bioseq.cli align ACGT AGT
    score 2
    ACGT
    A-GT
    $ python -m bioseq.cli fasta examples/sample.fasta
    seq1 120 bp GC 0.508
    seq2 48 bp GC 0.875

The work is in main() rather than at module level, so that the console
script entry point in pyproject.toml can call it and `python -m
bioseq.cli` still works.
"""

import argparse
import sys

from .align import needleman_wunsch
from .core import DNA, find_orfs, gc_content, reverse_complement, translate
from .io import read_fasta


def main(argv=None):
    parser = argparse.ArgumentParser(prog="bioseq", description="DNA sequence tools.")
    sub = parser.add_subparsers(dest="command", required=True)

    p_gc = sub.add_parser("gc", help="GC content of a sequence")
    p_gc.add_argument("sequence")

    p_rc = sub.add_parser("revcomp", help="reverse complement of a sequence")
    p_rc.add_argument("sequence")

    p_tr = sub.add_parser("translate", help="translate a sequence, frame 1")
    p_tr.add_argument("sequence")

    p_al = sub.add_parser("align", help="global alignment of two sequences")
    p_al.add_argument("a")
    p_al.add_argument("b")
    p_al.add_argument("--match", type=int, default=1)
    p_al.add_argument("--mismatch", type=int, default=-1)
    p_al.add_argument("--gap", type=int, default=-1)

    p_fa = sub.add_parser("fasta", help="one-line summary of every record in a FASTA file")
    p_fa.add_argument("path")

    p_or = sub.add_parser("orfs", help="open reading frames in a sequence")
    p_or.add_argument("sequence")
    p_or.add_argument("--min-aa", type=int, default=10)

    args = parser.parse_args(argv)

    try:
        if args.command == "gc":
            print(f"{gc_content(args.sequence):.4f}")

        elif args.command == "revcomp":
            print(reverse_complement(args.sequence))

        elif args.command == "translate":
            print(DNA(args.sequence).to_protein())

        elif args.command == "align":
            aln = needleman_wunsch(args.a, args.b, match=args.match,
                                   mismatch=args.mismatch, gap=args.gap)
            print(f"score {aln.score}")
            print(aln.seq_a)
            print(aln.seq_b)

        elif args.command == "fasta":
            for record in read_fasta(args.path):
                print(f"{record.id} {len(record)} bp GC {gc_content(record.seq):.3f}")

        elif args.command == "orfs":
            orfs = find_orfs(args.sequence, min_aa=args.min_aa)
            if not orfs:
                print(f"no ORFs of at least {args.min_aa} aa")
            for orf in orfs:
                print(orf)

    except (ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    return 0


if __name__ == "__main__":
    sys.exit(main())
