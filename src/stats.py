"""Functions that compute a statistic. Each one has a test with a hand-checked
example in tests/test_stats.py."""

import numpy as np
from scipy.stats import norm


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
