"""M4 tests: the slab lens of Marqués and Baena, spectral method.

Lengths are in wavelengths (lambda = 1, k0 = 2 pi). The slab has thickness d = 0.3, the source is at
z = 0 and the image plane at z = 2d.
"""

import numpy as np
import pytest
from scipy.special import hankel1

from wgsim import spectral

X = np.linspace(0, 0.7, 141)


def test_spectral_vacuum_is_the_green_function():
    """Without the slab the plane-wave integral must rebuild the field of a line source, (i/4) H0(k0 r).

    Checked at z = 0.6 and three values of x, to 1e-6. This tests the change of variables and the
    quadrature, independently of t_slab.
    """
    x = np.array([0.0, 0.1, 0.3])
    exact = 0.25j * hankel1(0, 2 * np.pi * np.hypot(x, 0.6))
    assert spectral.field(x, 0.6, 0.3, 1, 1, slab=False) == pytest.approx(exact, rel=1e-6)


@pytest.mark.parametrize("delta, w", [(0.1, 0.2785), (0.01, 0.2035), (0.001, 0.1586)])
def test_spectral_fwhm(delta, w):
    """Image width (FWHM of |E|^2 on the image plane) for eps = mu = -1 + i*delta.

    Lower losses let more evanescent waves through, so the image gets narrower: 0.2785, 0.2035 and
    0.1586 wavelengths for delta = 0.1, 0.01 and 0.001, all below the lambda/2 diffraction limit.
    """
    I = np.abs(spectral.image(X, 0.3, delta)) ** 2
    assert spectral.fwhm(X, I) == pytest.approx(w, abs=1e-3)


def test_tm_equals_te_when_eps_equals_mu():
    """With eps = mu, p = beta/(mu*beta0) (TE) and p = beta/(eps*beta0) (TM) are the same, so both
    polarizations must give the same image."""
    a = spectral.image(X[::10], 0.3, 0.01, pol="TE")
    b = spectral.image(X[::10], 0.3, 0.01, pol="TM")
    assert a == pytest.approx(b)


def test_fwhm_of_a_known_profile():
    """For exp(-x^2) the half maximum is at x = sqrt(ln 2), so the FWHM is 2*sqrt(ln 2)."""
    x = np.linspace(0, 2, 2001)
    assert spectral.fwhm(x, np.exp(-x**2)) == pytest.approx(2 * np.sqrt(np.log(2)), abs=1e-4)
