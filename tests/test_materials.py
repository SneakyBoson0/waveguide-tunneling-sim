import numpy as np
import pytest

from wgsim import materials as M

"""
Eq. (9) as written in the paper. The tests check that mu_xx < 0 exactly between 5.35 and 5.90 GHz
and is zero at 5.90 GHz (f0 + df).
"""
def test_mu_negative_only_between_f0_and_f0_plus_df():
    f = np.array([5.30e9, 5.36e9, 5.60e9, 5.89e9, 5.91e9])
    mu = M.mu_xx_lorentz(f).real
    assert list(mu < 0) == [False, True, True, True, False]


def test_mu_zero_at_upper_band_edge():
    assert M.mu_xx_lorentz(5.90e9) == pytest.approx(0.0, abs=1e-12)

# Sign of the damping term: with exp(-i omega t) losses must give Im mu > 0.
def test_damping_gives_positive_imaginary_part():
    assert M.mu_xx_lorentz(5.5e9, gamma=1e7).imag > 0


def test_lossy_lhm_sign():
    assert M.lossy_lhm(0.01) == -1 + 0.01j
