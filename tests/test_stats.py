"""Tests for src/stats.py with hand-checked or published values."""

import numpy as np
import pytest

from stats import (chromosome_offsets, confidence_interval, expected_neglog10_p,
                   f_statistic, genomic_lambda, neglog10_p_from_z, qq_points, wald_ratio)


def test_pvalue_easy_case():
    # z = 1.96 is the textbook value for a two-sided p of 0.05,
    # and -log10(0.05) = 1.30.
    assert neglog10_p_from_z(1.96) == pytest.approx(1.30, abs=0.005)


def test_pvalue_real_case_from_uk_biobank():
    # rs11591147 in the UK Biobank PCSK9 file (the plan): beta -1.15328,
    # SE 0.0277856, stored -log10 p 375.81. That value was computed by
    # someone else's software. A plain p-value would underflow to 0 here.
    z = -1.15328 / 0.0277856
    assert neglog10_p_from_z(z) == pytest.approx(375.81, abs=0.005)


def test_pvalue_ignores_the_sign_of_z():
    assert neglog10_p_from_z(-3.0) == neglog10_p_from_z(3.0)


def test_pvalue_of_zero_effect():
    # z = 0: p = 1, and -log10(1) = 0.
    assert neglog10_p_from_z(0.0) == 0.0


def test_pvalue_stays_finite_for_a_huge_z():
    # Here p is far below 1e-308, the smallest number a computer can hold.
    assert np.isfinite(neglog10_p_from_z(200.0))
    assert neglog10_p_from_z(200.0) > 8000


def test_pvalue_works_on_an_array():
    result = neglog10_p_from_z(np.array([0.0, 1.96, -1.96]))
    assert result == pytest.approx([0.0, 1.30, 1.30], abs=0.005)


def test_lambda_hand_example():
    # z = 1, 2, 3 -> z squared = 1, 4, 9 -> median 4 -> 4 / 0.4549 = 8.79.
    assert genomic_lambda([1.0, 2.0, 3.0]) == pytest.approx(8.79, abs=0.005)


def test_lambda_of_pure_chance_is_one():
    # One million z values drawn from pure chance, with a fixed seed.
    z = np.random.default_rng(1).standard_normal(1_000_000)
    assert 0.99 < genomic_lambda(z) < 1.01


def test_lambda_sees_inflation():
    # If every z is 10% too large, z squared is 21% too large (1.1 * 1.1 = 1.21).
    z = np.random.default_rng(1).standard_normal(1_000_000)
    assert genomic_lambda(1.1 * z) == pytest.approx(1.21 * genomic_lambda(z))


def test_expected_pvalues_for_four_tests():
    # n = 4: expected p = 0.125, 0.375, 0.625, 0.875.
    # -log10 of these: 0.903, 0.426, 0.204, 0.058.
    result = expected_neglog10_p([1, 2, 3, 4], n=4)
    assert result == pytest.approx([0.903, 0.426, 0.204, 0.058], abs=0.0005)


def test_qq_points_small_table_keeps_everything_sorted():
    expected, observed = qq_points([0.1, 2.0, 0.5, 1.0])
    assert list(observed) == [2.0, 1.0, 0.5, 0.1]          # largest first
    assert expected == pytest.approx([0.903, 0.426, 0.204, 0.058], abs=0.0005)


def test_qq_points_thins_a_large_table_without_changing_values():
    values = np.random.default_rng(2).exponential(size=50_000)
    expected, observed = qq_points(values, n_top=100, n_rest=50)
    assert 100 <= len(observed) <= 150
    # The 100 largest values are all there, in order.
    assert list(observed[:100]) == sorted(values, reverse=True)[:100]
    # The smallest value is the last point.
    assert observed[-1] == values.min()
    # Expected values go down as the rank goes up.
    assert np.all(np.diff(expected) < 0)


def test_chromosome_offsets():
    offsets = chromosome_offsets({"chr1": 100, "chr2": 50, "chrX": 30})
    assert offsets == {"chr1": 0, "chr2": 100, "chrX": 150}


def test_f_statistic():
    # beta 0.5, SE 0.05: z = 10, F = 100.
    assert f_statistic(0.5, 0.05) == pytest.approx(100.0)
    assert f_statistic(-0.5, 0.05) == pytest.approx(100.0)       # the sign does not matter


def test_wald_ratio_hand_example():
    # Outcome effect 0.2 (SE 0.02), exposure effect 0.5 (SE 0.05).
    # ratio = 0.2 / 0.5 = 0.4
    # se^2  = 0.02^2 / 0.5^2 + 0.2^2 * 0.05^2 / 0.5^4
    #       = 0.0004 / 0.25  + 0.04 * 0.0025 / 0.0625
    #       = 0.0016 + 0.0016 = 0.0032        se = 0.05657
    ratio, se = wald_ratio(0.2, 0.02, 0.5, 0.05)
    assert ratio == pytest.approx(0.4)
    assert se == pytest.approx(0.05657, abs=0.00001)


def test_wald_ratio_does_not_depend_on_the_allele_counted():
    # Counting the other allele flips the sign of both effects. Their ratio,
    # and its standard error, must stay the same.
    assert wald_ratio(-0.2, 0.02, -0.5, 0.05) == wald_ratio(0.2, 0.02, 0.5, 0.05)


def test_wald_ratio_with_an_exact_exposure_effect():
    # If the exposure effect had no uncertainty, only the first part remains:
    # se = 0.02 / 0.5 = 0.04.
    ratio, se = wald_ratio(0.2, 0.02, 0.5, 0.0)
    assert se == pytest.approx(0.04)


def test_confidence_interval():
    # 0.4 plus and minus 1.96 * 0.05657 = 0.4 -/+ 0.1109
    low, high = confidence_interval(0.4, 0.05657)
    assert low == pytest.approx(0.2891, abs=0.0001)
    assert high == pytest.approx(0.5109, abs=0.0001)
