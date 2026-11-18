"""Tests for src/harmonise.py, worked out by hand."""

import pytest

from harmonise import beta_for_allele, switch_effect_allele, trim_shared_letters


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
