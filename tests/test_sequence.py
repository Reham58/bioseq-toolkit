import pytest
from bioseq.sequence import (
    reverse_complement, gc_content, transcribe, translate, find_orfs,
    kmer_counts, kmer_frequencies, validate_dna, DNASequence,
)


class TestValidation:
    def test_uppercases_and_strips(self):
        assert validate_dna("  atgc\n") == "ATGC"

    def test_rejects_protein(self):
        with pytest.raises(ValueError, match="not a DNA sequence"):
            validate_dna("ATGXZ")

    def test_rejects_non_string(self):
        with pytest.raises(TypeError):
            validate_dna(1234)

    def test_accepts_n(self):
        assert validate_dna("ATNGC") == "ATNGC"


class TestReverseComplement:
    def test_known_case(self):
        assert reverse_complement("ATGC") == "GCAT"

    def test_n_is_preserved(self):
        assert reverse_complement("ATNGC") == "GCNAT"

    def test_is_its_own_inverse(self):
        seq = "ATGCGTAGCTAGCTAGC"
        assert reverse_complement(reverse_complement(seq)) == seq

    def test_empty(self):
        assert reverse_complement("") == ""


class TestGCContent:
    def test_half(self):
        assert gc_content("GGCCAATT") == 0.5

    def test_all_gc(self):
        assert gc_content("GCGC") == 1.0

    def test_none(self):
        assert gc_content("ATAT") == 0.0

    def test_n_excluded_from_denominator(self):
        # Two of four known bases are G/C; the two Ns are not counted.
        assert gc_content("GCATNN") == pytest.approx(0.5)

    def test_all_n_returns_zero(self):
        assert gc_content("NNNN") == 0.0

    def test_empty_returns_zero(self):
        assert gc_content("") == 0.0


class TestTranscribe:
    def test_replaces_t_with_u(self):
        assert transcribe("ATGC") == "AUGC"

    def test_leaves_other_bases(self):
        assert transcribe("GGCC") == "GGCC"


class TestTranslate:
    def test_simple_peptide(self):
        assert translate("ATGGCCTAA") == "MA*"

    def test_stops_at_first_stop(self):
        assert translate("ATGTAAATGGCC") == "M*"

    def test_reads_through_when_asked(self):
        assert translate("ATGTAAATGGCC", stop_at_stop=False) == "M*MA"

    def test_trailing_partial_codon_ignored(self):
        assert translate("ATGGCCT", stop_at_stop=False) == "MA"

    def test_codon_with_n_is_unknown(self):
        assert translate("ATGNCC", stop_at_stop=False) == "MX"


class TestFindORFs:
    def test_finds_a_long_orf(self):
        seq = "AAA" + "ATG" + "GCC" * 11 + "TAA" + "TTT"
        orfs = find_orfs(seq, min_aa=10, both_strands=False)
        assert len(orfs) == 1
        assert orfs[0]["length_aa"] == 12
        assert orfs[0]["protein"].startswith("MA")
        assert orfs[0]["strand"] == "+"

    def test_short_orfs_filtered_out(self):
        seq = "ATGGCCTAA"  # 2 amino acids
        assert find_orfs(seq, min_aa=10) == []

    def test_finds_orf_on_reverse_strand(self):
        forward = "ATG" + "GCC" * 11 + "TAA"
        seq = "TTTT" + reverse_complement(forward)
        orfs = find_orfs(seq, min_aa=10, both_strands=True)
        assert any(o["strand"] == "-" for o in orfs)

    def test_orf_without_stop_is_not_reported(self):
        assert find_orfs("ATG" + "GCC" * 20, min_aa=5) == []

    def test_results_sorted_longest_first(self):
        seq = ("ATG" + "GCC" * 20 + "TAA") + ("ATG" + "GCC" * 10 + "TAA")
        orfs = find_orfs(seq, min_aa=5, both_strands=False)
        lengths = [o["length_aa"] for o in orfs]
        assert lengths == sorted(lengths, reverse=True)


class TestKmers:
    def test_counts_overlapping(self):
        assert kmer_counts("ATGATG", k=3)["ATG"] == 2

    def test_number_of_kmers(self):
        assert sum(kmer_counts("ATGCA", k=2).values()) == 4

    def test_frequencies_sum_to_one(self):
        freqs = kmer_frequencies("ATGCATGCATGC", k=3)
        assert sum(freqs.values()) == pytest.approx(1.0)

    def test_k_too_large(self):
        with pytest.raises(ValueError):
            kmer_counts("ATG", k=10)

    def test_k_zero(self):
        with pytest.raises(ValueError):
            kmer_counts("ATG", k=0)


class TestDNASequence:
    def test_length_and_repr(self):
        s = DNASequence("ATGC", "test1")
        assert len(s) == 4
        assert "test1" in repr(s)

    def test_long_repr_is_truncated(self):
        s = DNASequence("A" * 100, "long")
        assert "..." in repr(s)

    def test_methods_match_functions(self):
        s = DNASequence("GGCCAATT", "x")
        assert s.gc_content() == gc_content("GGCCAATT")
        assert s.reverse_complement().seq == reverse_complement("GGCCAATT")

    def test_equality(self):
        assert DNASequence("ATGC", "a") == DNASequence("ATGC", "a")
        assert DNASequence("ATGC", "a") != DNASequence("ATGC", "b")

    def test_invalid_sequence_rejected_at_construction(self):
        with pytest.raises(ValueError):
            DNASequence("ATGZ", "bad")
