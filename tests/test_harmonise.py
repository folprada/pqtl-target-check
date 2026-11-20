"""Tests for src/harmonise.py, worked out by hand."""

import pytest

from harmonise import (beta_for_allele, harmonise_to_allele, is_same_test_mirrored,
                       is_strand_ambiguous, switch_effect_allele, trim_shared_letters)


def test_switching_flips_sign_and_frequency():
    # T: beta -0.5, frequency 0.02  ->  G: beta +0.5, frequency 0.98
    assert switch_effect_allele(-0.5, 0.02) == (0.5, 0.98)


def test_switching_twice_gives_back_the_original():
    beta, freq = switch_effect_allele(*switch_effect_allele(-0.8924, 0.01208))
    assert beta == -0.8924
    assert freq == pytest.approx(0.01208)


def test_beta_for_the_effect_allele_is_unchanged():
    assert beta_for_allele(-0.89, "T", "G", wanted_allele="T") == -0.89


def test_beta_for_the_other_allele_flips():
    # A source says: allele G, compared with T, has beta -0.16.
    # Per copy of T that is +0.16.
    assert beta_for_allele(-0.16, "G", "T", wanted_allele="T") == 0.16


def test_beta_ignores_upper_and_lower_case():
    # The CAD file writes alleles in lower case.
    assert beta_for_allele(-0.25, "t", "g", wanted_allele="T") == -0.25
    assert beta_for_allele(-0.25, "t", "g", wanted_allele="G") == 0.25


def test_beta_for_an_allele_that_is_not_there():
    # Wanted allele A, but the source describes G against T.
    assert beta_for_allele(-0.16, "G", "T", wanted_allele="A") is None


def test_beta_with_the_placeholder_allele():
    # deCODE writes '!' for "any allele that is not the effect allele".
    assert beta_for_allele(0.17, "!", "CGCG", wanted_allele="CGCG") == -0.17


def test_trim_one_letter_change_with_a_shared_tail():
    assert trim_shared_letters("TGGAGC", "CGGAGC") == ("T", "C")


def test_trim_short_insertion():
    # TGGG against TGGGG: remove the shared GGG at the end -> T against TG.
    assert trim_shared_letters("TGGG", "TGGGG") == ("T", "TG")


def test_trim_shared_start():
    # GAT against GAC: nothing shared at the end, GA shared at the start -> T against C.
    assert trim_shared_letters("GAT", "GAC") == ("T", "C")


def test_trim_leaves_simple_pairs_alone():
    assert trim_shared_letters("T", "G") == ("T", "G")
    assert trim_shared_letters("T", "TGACA") == ("T", "TGACA")


def test_trim_cannot_work_on_equal_alleles_or_the_placeholder():
    assert trim_shared_letters("CGGA", "CGGA") == ("CGGA", "CGGA")
    assert trim_shared_letters("ACTTT", "!") == ("ACTTT", "!")


def test_strand_trap_pairs():
    # A/T and C/G read the same on both strands, with the alleles swapped.
    assert is_strand_ambiguous("A", "T")
    assert is_strand_ambiguous("T", "A")
    assert is_strand_ambiguous("C", "G")
    assert is_strand_ambiguous("g", "c")


def test_pairs_that_are_safe():
    # G/T (our variant) becomes C/A on the other strand: clearly different letters.
    assert not is_strand_ambiguous("G", "T")
    assert not is_strand_ambiguous("A", "G")
    assert not is_strand_ambiguous("C", "T")
    assert not is_strand_ambiguous("T", "TGACA")      # an insertion


def test_harmonise_when_the_file_already_counts_the_wanted_allele():
    result = harmonise_to_allele(-0.25, 0.015, "t", "g", wanted_allele="T")
    assert result == {"beta": -0.25, "freq": 0.015, "flipped": False}


def test_harmonise_when_the_file_counts_the_other_allele():
    # File: G is the effect allele, beta +0.43, frequency of G 0.984.
    # Per copy of T: beta -0.43, frequency 0.016.
    result = harmonise_to_allele(0.43, 0.984, "G", "T", wanted_allele="T")
    assert result["beta"] == -0.43
    assert result["freq"] == pytest.approx(0.016)
    assert result["flipped"] is True


def test_harmonise_refuses_an_allele_that_is_not_there():
    assert harmonise_to_allele(0.43, 0.984, "G", "A", wanted_allele="T") is None


def test_mirrored_rows_are_one_test():
    # The two rows of the protein file at chr1:53,805,966:
    #   C:C  beta +0.9069  SE 0.049173  N 35367
    #   A:C  beta -0.9069  SE 0.049173  N 35367
    assert is_same_test_mirrored(0.9069, 0.049173, 35367, -0.9069, 0.049173, 35367)


def test_rows_that_are_not_mirrors():
    assert not is_same_test_mirrored(0.9069, 0.049173, 35367, 0.9069, 0.049173, 35367)    # same sign
    assert not is_same_test_mirrored(0.9069, 0.049173, 35367, -0.9068, 0.049173, 35367)   # other beta
    assert not is_same_test_mirrored(0.9069, 0.049173, 35367, -0.9069, 0.049174, 35367)   # other SE
    assert not is_same_test_mirrored(0.9069, 0.049173, 35367, -0.9069, 0.049173, 35366)   # other N


def test_two_rows_with_beta_zero_are_not_called_mirrors():
    assert not is_same_test_mirrored(0.0, 0.05, 35000, 0.0, 0.05, 35000)
