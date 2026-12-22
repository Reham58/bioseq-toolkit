import pytest
from bioseq.alignment import needleman_wunsch, smith_waterman, GAP


class TestNeedlemanWunsch:
    def test_identical_sequences_align_perfectly(self):
        aln = needleman_wunsch("ATGC", "ATGC")
        assert aln.seq_a == "ATGC"
        assert aln.seq_b == "ATGC"
        assert aln.score == 4
        assert aln.identity == 1.0

    def test_aligned_strings_are_equal_length(self):
        aln = needleman_wunsch("GATTACA", "GCATGCU")
        assert len(aln.seq_a) == len(aln.seq_b)

    def test_alignment_is_global(self):
        # Every residue of both inputs must appear in the output.
        a, b = "AAAGGG", "GGG"
        aln = needleman_wunsch(a, b)
        assert aln.seq_a.replace(GAP, "") == a
        assert aln.seq_b.replace(GAP, "") == b

    def test_gap_is_inserted_for_length_difference(self):
        aln = needleman_wunsch("ATGC", "ATC")
        assert GAP in aln.seq_a or GAP in aln.seq_b

    def test_score_falls_with_mismatches(self):
        same = needleman_wunsch("ATGC", "ATGC").score
        diff = needleman_wunsch("ATGC", "ATGA").score
        assert diff < same

    def test_empty_against_sequence(self):
        aln = needleman_wunsch("", "ATG")
        assert aln.seq_a == GAP * 3
        assert aln.seq_b == "ATG"

    def test_symmetric_score(self):
        assert needleman_wunsch("ATGCA", "TGCAT").score == needleman_wunsch("TGCAT", "ATGCA").score


class TestSmithWaterman:
    def test_finds_the_embedded_match(self):
        aln = smith_waterman("AAAGGGTTTAAA", "CCCGGGTTTCCC")
        assert aln.seq_a == "GGGTTT"
        assert aln.seq_b == "GGGTTT"
        assert aln.identity == 1.0

    def test_reports_start_positions(self):
        aln = smith_waterman("AAAGGGTTTAAA", "CCCGGGTTTCCC")
        assert aln.start_a == 3
        assert aln.start_b == 3

    def test_score_never_negative(self):
        assert smith_waterman("AAAA", "TTTT").score >= 0

    def test_local_beats_global_on_embedded_motif(self):
        a, b = "TTTTTTTTATGCATGC", "ATGCATGCGGGGGGGG"
        assert smith_waterman(a, b).identity > needleman_wunsch(a, b).identity

    def test_identical_sequences(self):
        aln = smith_waterman("ATGCATGC", "ATGCATGC")
        assert aln.seq_a == "ATGCATGC"
        assert aln.identity == 1.0


class TestAlignmentObject:
    def test_identity_counts_gaps_against(self):
        aln = needleman_wunsch("ATGC", "ATC")
        assert 0.0 < aln.identity < 1.0

    def test_str_has_three_lines(self):
        assert len(str(needleman_wunsch("ATGC", "ATGC")).split("\n")) == 4

    def test_identity_of_empty_alignment(self):
        from bioseq.alignment import Alignment
        assert Alignment("", "", 0).identity == 0.0
