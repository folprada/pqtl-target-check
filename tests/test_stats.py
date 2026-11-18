"""Tests for src/stats.py with hand-checked or published values."""

import numpy as np
import pytest

from stats import neglog10_p_from_z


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
