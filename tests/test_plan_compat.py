"""Tests for the names and outputs the other repositories depend on.

dna-regulatory-cnn imports count_kmers from bioseq.core for its k-mer
feature baseline, and the project README documents a specific set of
module paths, method names and command outputs. Those are a public
interface: if one of them is renamed, a notebook in another repository
stops running, and nothing in that repository's own tests would catch
it. These tests exist so the break shows up here instead.
"""

import subprocess
import sys

import pytest


class TestModulePaths:
    """Both the current and the original module names must resolve."""

    def test_core_exposes_the_sequence_functions(self):
        from bioseq.core import (count_kmers, gc_content, reverse_complement,
                                 transcribe, translate)
        assert gc_content("ATGC") == 0.5
        assert reverse_complement("ATGC") == "GCAT"
        assert transcribe("ATGC") == "AUGC"
        assert translate("ATGGCCTAA") == "MA*"
        assert count_kmers("ATGATG", 3)["ATG"] == 2

    def test_align_exposes_needleman_wunsch(self):
        from bioseq.align import needleman_wunsch
        assert needleman_wunsch("ACGT", "AGT").score == 2

    def test_sequence_is_still_importable(self):
        from bioseq.core import gc_content as from_core
        from bioseq.sequence import gc_content as from_sequence
        assert from_core is from_sequence

    def test_alignment_is_still_importable(self):
        from bioseq.align import needleman_wunsch as from_align
        from bioseq.alignment import needleman_wunsch as from_alignment
        assert from_align is from_alignment

    def test_count_kmers_and_kmer_counts_are_the_same_function(self):
        from bioseq.core import count_kmers, kmer_counts
        assert count_kmers is kmer_counts


class TestDocumentedOutputs:
    """The exact values printed in the README."""

    def test_needleman_wunsch_unpacks_as_a_tuple(self):
        from bioseq.align import needleman_wunsch
        assert tuple(needleman_wunsch("ACGT", "AGT")) == (2, "ACGT", "A-GT")

    def test_dna_class_short_methods(self):
        from bioseq.core import DNA
        d = DNA("ATGGCCTAA", name="example")
        assert round(d.gc(), 3) == 0.444
        assert d.revcomp() == "TTAGGCCAT"
        assert d.to_protein() == "MA"
        assert d.kmers(3)["ATG"] == 1
        assert d.name == "example"

    def test_to_protein_drops_the_stop_but_translate_keeps_it(self):
        from bioseq.core import DNA, translate
        assert translate("ATGGCCTAA") == "MA*"
        assert DNA("ATGGCCTAA").to_protein() == "MA"

    def test_dna_accepts_identifier_as_well_as_name(self):
        from bioseq.core import DNA
        assert DNA("ATGC", identifier="a").name == "a"
        assert DNA("ATGC", name="b").name == "b"


class TestCommandLine:
    """`python -m bioseq.cli <command>` must print what the README says."""

    @staticmethod
    def run(*args):
        result = subprocess.run([sys.executable, "-m", "bioseq.cli", *args],
                                capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
        return result.stdout

    def test_gc(self):
        assert self.run("gc", "ATGC") == "0.5000\n"

    def test_revcomp(self):
        assert self.run("revcomp", "ATGC") == "GCAT\n"

    def test_translate(self):
        assert self.run("translate", "ATGGCCTAA") == "MA\n"

    def test_align(self):
        assert self.run("align", "ACGT", "AGT") == "score 2\nACGT\nA-GT\n"

    def test_fasta(self, tmp_path):
        path = tmp_path / "ex.fasta"
        path.write_text(">gene_one\nATGGCCTAA\n>gene_two\nGGGCCCGG\n")
        assert self.run("fasta", str(path)) == (
            "gene_one 9 bp GC 0.444\n"
            "gene_two 8 bp GC 1.000\n"
        )

    def test_invalid_input_exits_nonzero_rather_than_printing_a_wrong_answer(self):
        result = subprocess.run([sys.executable, "-m", "bioseq.cli", "gc", "ATGZ"],
                                capture_output=True, text=True)
        assert result.returncode == 1
        assert "error" in result.stderr.lower()
