import pytest

from bioseq.core import (gc_content, reverse_complement, transcribe,
                         translate, read_fasta, count_kmers)


def test_gc_content_all_gc():
    assert gc_content("GGCC") == 1.0


def test_gc_content_no_gc():
    assert gc_content("ATAT") == 0.0


def test_gc_content_half():
    assert gc_content("ATGC") == 0.5


def test_gc_content_empty_is_zero():
    assert gc_content("") == 0.0


def test_gc_content_is_case_insensitive():
    assert gc_content("ggcc") == gc_content("GGCC")


def test_reverse_complement_known_case():
    assert reverse_complement("ATGC") == "GCAT"


def test_reverse_complement_twice_is_identity():
    seq = "ATGCGTACGTTAGC"
    assert reverse_complement(reverse_complement(seq)) == seq


def test_transcribe_replaces_t_with_u():
    assert transcribe("ATGC") == "AUGC"
    assert "T" not in transcribe("TTTT")


def test_translate_stops_at_stop_codon():
    assert translate("ATGGCCTAA") == "MA"


def test_translate_ignores_trailing_partial_codon():
    assert translate("ATGGCCT") == "MA"


def test_count_kmers_overlapping():
    assert count_kmers("AAGA", 2) == {"AA": 1, "AG": 1, "GA": 1}


def test_count_kmers_k_equals_length():
    assert count_kmers("ACGT", 4) == {"ACGT": 1}


def test_read_fasta_keeps_the_last_record():
    records = read_fasta("data/two_records.fasta")
    assert list(records) == ["seq1", "seq2"]
    assert [len(s) for s in records.values()] == [120, 60]


def test_read_fasta_joins_wrapped_lines():
    records = read_fasta("data/sequence.fasta")
    assert len(records["NM_000546.6"]) == 2512


# --- the ones that matter most: bad input ---

def test_rejects_non_dna_characters():
    with pytest.raises(ValueError):
        gc_content("ATBX")


def test_rejects_rna_input():
    with pytest.raises(ValueError):
        gc_content("AUGC")


def test_rejects_k_below_one():
    with pytest.raises(ValueError):
        count_kmers("ACGT", 0)
