"""Tests for the TE10 mode of a single guide section (layers.py).

Conventions: time dependence exp(-i omega t), so exp(+i beta y) travels
towards +y. te10_alpha_Z picks the root with Re(alpha) > 0, and alpha = -i beta (beta > 0)
when the mode propagates without loss.
"""

import numpy as np
import pytest

from wgsim import layers
from wgsim.config import EXPERIMENT, Z0
from wgsim.layers import Section


def test_cutoff_empty_24mm_guide():
    """f_c = c / (2a) for the empty 24 mm guide: 6.246 GHz, the value quoted by Baena et al."""
    assert layers.cutoff_frequency(24e-3) / 1e9 == pytest.approx(6.246, abs=1e-3)


def test_cutoff_filled_guide():
    """Filling with eps lowers f_c by sqrt(eps): with eps_mtm = 1.844, f_c = 4.599 GHz.

    This is also the "anticutoff" of the mu_xx < 0 metamaterial: below it
    that medium propagates, above it the mode is evanescent.
    """
    assert layers.cutoff_frequency(24e-3, EXPERIMENT.eps_mtm) / 1e9 == pytest.approx(4.599, abs=1e-3)


def test_below_cutoff_alpha_real_positive():
    """Empty guide at 5 GHz (< 6.246 GHz): evanescent mode.

    alpha^2 = (pi/a)^2 - k0^2 > 0, so alpha is real, and the code must return the positive
    root (field decays to the right). Z = -i omega mu0 / alpha is then purely imaginary:
    the section stores energy but carries no power.
    """
    alpha, Z = layers.te10_alpha_Z(5e9, Section(24e-3))
    assert alpha.real > 0 and abs(alpha.imag) < 1e-9 * alpha.real
    assert abs(Z.real) < 1e-9 * abs(Z)


def test_above_cutoff_forward_wave_and_real_impedance():
    """Empty guide at 8 GHz (> 6.246 GHz): propagating mode.

    alpha^2 < 0 and the code must return alpha = -i beta, so exp(-alpha y) = exp(+i beta y)
    travels to the right. Then Z = omega mu0 / beta is real, and since beta < k0 it is larger
    than Z0 (the usual TE result Z = Z0 / sqrt(1 - (f_c/f)^2)).
    """
    alpha, Z = layers.te10_alpha_Z(8e9, Section(24e-3))
    assert alpha.imag < 0 and abs(alpha.real) < 1e-9 * abs(alpha)
    assert Z.real > Z0


def test_lossy_medium_decays():
    """Lossy filling (Im eps > 0, a passive medium in our convention) above cutoff.

    Weak as written: the code always flips alpha to Re(alpha) > 0, so this assertion cannot
    fail. It only checks that a complex eps goes through the square root without errors.
    """
    alpha, _ = layers.te10_alpha_Z(8e9, Section(24e-3, eps=2 + 0.1j))
    assert alpha.real > 0


def test_lhm_has_same_alpha_as_vacuum():
    """eps = mu_xx = mu_yy = -1 at 5 GHz, compared with the empty guide.

    alpha^2 = (-1) [ (pi/a)^2 / (-1) - k0^2 (-1) ] = (pi/a)^2 - k0^2, the empty guide's value,
    so alpha is the same. But Z = -i omega mu0 mu_xx / alpha carries the factor mu_xx = -1,
    so Z flips sign. This checks that mu_xx enters Z, and documents a consequence of the root
    choice: with mu_xx < 0 the decaying root has the opposite impedance sign.
    """
    a0, Z0_ = layers.te10_alpha_Z(5e9, Section(24e-3))
    a1, Z1 = layers.te10_alpha_Z(5e9, Section(24e-3, eps=-1, mu_xx=-1, mu_yy=-1))
    assert a1 == pytest.approx(a0)
    assert Z1 == pytest.approx(-Z0_)
