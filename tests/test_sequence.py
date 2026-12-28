import pytest

from bioseq.sequence import Sequence, DNA, Protein


def test_len_str_and_default_name():
    d = DNA("ACGT")
    assert len(d) == 4
    assert str(d) == "ACGT"
    assert d.name == "unnamed"


def test_sequence_is_upcased_on_construction():
    assert str(DNA("acgt")) == "ACGT"


def test_repr_uses_the_subclass_name():
    assert repr(DNA("ACGT", name="x")) == "DNA('x', 4 nt)"


def test_protein_repr_overrides_to_amino_acids():
    assert repr(Protein("MA", name="p")) == "Protein('p', 2 aa)"


def test_equality_is_by_content():
    assert DNA("ACGT") == DNA("ACGT")
    assert DNA("ACGT") != DNA("TGCA")


def test_equality_guards_against_other_types():
    assert (DNA("ACGT") == 7) is False


def test_gc_delegates_to_core():
    assert DNA("GGCC").gc() == 1.0


def test_revcomp_returns_dna_not_a_string():
    rc = DNA("ATGC").revcomp()
    assert isinstance(rc, DNA)
    assert str(rc) == "GCAT"


def test_revcomp_carries_a_derived_name():
    assert DNA("ATGC", name="demo").revcomp().name == "demo_rc"


def test_revcomp_twice_is_identity():
    d = DNA("ATGCGTACGTTAGC")
    assert d.revcomp().revcomp() == d


def test_to_rna_returns_a_string():
    assert DNA("ATGC").to_rna() == "AUGC"


def test_to_protein_returns_a_protein_and_stops_at_the_stop_codon():
    p = DNA("ATGGCCTAA").to_protein()
    assert isinstance(p, Protein)
    assert str(p) == "MA"


def test_methods_chain():
    assert str(DNA("ATGGCCTAA").revcomp().to_protein()) == "LGH"


def test_kmers_delegates_to_core():
    assert DNA("AAGA").kmers(2) == {"AA": 1, "AG": 1, "GA": 1}


def test_molecular_weight_subtracts_one_water_per_bond():
    # Met 149.2 + Ala 89.1, less 18.02 for the single peptide bond
    assert Protein("MA").molecular_weight() == 220.28


def test_molecular_weight_of_one_residue_subtracts_nothing():
    assert Protein("A").molecular_weight() == 89.1


def test_molecular_weight_rejects_unknown_residues():
    with pytest.raises(ValueError):
        Protein("MAX").molecular_weight()


def test_invalid_dna_is_caught_when_a_method_needs_it():
    # construction is permissive; the core validator is what guards
    with pytest.raises(ValueError):
        DNA("XYZ").gc()


def test_molecular_weight_of_an_empty_protein_is_zero():
    # a sequence that is nothing but a stop codon translates to ""
    assert Protein("").molecular_weight() == 0.0
    assert DNA("TAA").to_protein().molecular_weight() == 0.0


def test_sequences_are_hashable():
    # defining __eq__ sets __hash__ to None unless it is defined too
    assert len({DNA("ACGT"), DNA("ACGT")}) == 1
    assert {DNA("ACGT"): "ok"}[DNA("ACGT")] == "ok"


def test_equal_sequences_hash_equal():
    assert hash(DNA("ACGT")) == hash(DNA("ACGT"))


def test_base_class_repr_does_not_claim_nucleotides():
    # the unit comes from the class, so a bare Sequence does not report "nt"
    assert repr(Sequence("MA", name="s")) == "Sequence('s', 2 residues)"
    assert repr(DNA("ACGT", name="d")) == "DNA('d', 4 nt)"
    assert repr(Protein("MA", name="p")) == "Protein('p', 2 aa)"


def test_equality_defers_to_the_other_operand():
    # __eq__ returns NotImplemented, not False, so the reflected comparison runs
    class Answers:
        def __eq__(self, other):
            return "mine"
    assert (DNA("ACGT") == Answers()) == "mine"
    assert (DNA("ACGT") == 7) is False
