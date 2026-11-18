"""Functions that compute a statistic. Each one has a test with a hand-checked
example in tests/test_stats.py."""

import numpy as np
from scipy.stats import chi2, norm

# The median that z squared has under pure chance. z squared then follows the
# chi-square distribution with 1 degree of freedom, whose median is 0.4549.
CHI2_MEDIAN = chi2.ppf(0.5, df=1)


def neglog10_p_from_z(z):
    """Return -log10 of the two-sided p-value of a z statistic.

    z = beta / SE. If there is no real effect, z follows the standard normal
    bell curve. The two-sided p-value is the chance of a z at least this far
    from zero, in either direction: p = 2 * (area of the curve beyond |z|).

    The work is done on the log scale from the start. For a large z the
    p-value itself is too small for the computer (below about 1e-308) and
    would become 0. This is called underflow. norm.logsf gives the natural
    log of the area beyond |z| directly, so nothing is lost:

        log(p)     = log(2) + logsf(|z|)
        -log10(p)  = -log(p) / log(10)

    `z` can be one number or a numpy array.
    """
    log_p = np.log(2) + norm.logsf(np.abs(z))
    # "+ 0.0" turns the odd value -0.0 (for z = 0) into a plain 0.0.
    return -log_p / np.log(10) + 0.0


def genomic_lambda(z):
    """Return lambda: the median of z squared, divided by the median it would
    have under pure chance (0.4549).

    About 1.0 means the bulk of the test statistics looks like chance, which is
    what a healthy GWAS shows, because most variants have no effect. Well above
    1 means the statistics are too large across the board.
    """
    z = np.asarray(z, dtype=float)
    return float(np.median(z ** 2) / CHI2_MEDIAN)


def expected_neglog10_p(ranks, n):
    """Return the -log10 p-values that pure chance would give, for a QQ plot.

    Sort n p-values from smallest to largest. Under pure chance they are
    spread evenly between 0 and 1, so the one with rank i (1 = smallest) is
    expected at (i - 0.5) / n. Returns -log10 of that for the given ranks.
    """
    ranks = np.asarray(ranks, dtype=float)
    return -np.log10((ranks - 0.5) / n)


def qq_points(observed_neglog10_p, n_top=10_000, n_rest=2_000):
    """Return (expected, observed) -log10 p for a QQ plot, thinned for drawing.

    All values are sorted from largest to smallest and get their rank. Drawing
    millions of points is pointless, so only some ranks are kept: every one of
    the `n_top` largest values (the interesting end), and `n_rest` ranks spread
    evenly on the log scale over the rest. No value is changed; the thinning
    only decides which points are drawn.
    """
    observed = np.sort(np.asarray(observed_neglog10_p, dtype=float))[::-1]
    n = len(observed)
    top = np.arange(1, min(n_top, n) + 1)
    if n > n_top:
        rest = np.unique(np.round(np.logspace(np.log10(n_top), np.log10(n), n_rest)).astype(int))
        ranks = np.unique(np.concatenate([top, rest]))
    else:
        ranks = top
    return expected_neglog10_p(ranks, n), observed[ranks - 1]


def chromosome_offsets(lengths):
    """Return where each chromosome starts on the x axis of a Manhattan plot.

    `lengths` is a dictionary {chromosome: length} in plotting order. The
    chromosomes are laid end to end: the first starts at 0, the second where
    the first ends, and so on. A variant is drawn at offset + position.
    """
    offsets = {}
    start = 0
    for chromosome, length in lengths.items():
        offsets[chromosome] = start
        start += length
    return offsets
