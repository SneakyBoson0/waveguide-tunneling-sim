"""M3 tests of the 2D FDFD solver (fdfd2d.py).

The checks use an empty straight 24 mm guide, where the exact TE10 alpha and beta are known
from layers.te10_alpha_Z.
"""

import numpy as np
import pytest

from wgsim import fdfd2d, layers
from wgsim.config import C0
from wgsim.layers import Section


def straight_guide(f, a=24e-3, length=0.24, h=0.5e-3, eps=1.0, n_pml=60):
    """Straight guide, PEC walls at x = 0 and a, PML at both ends, TE10 line source in the middle."""
    Nx, Ny = int(round(a / h)), int(round(length / h))
    k0 = 2 * np.pi * f / C0
    e = np.full((Nx, Ny), eps, complex)
    one = np.ones((Nx, Ny), complex)
    free = np.ones((Nx + 1, Ny + 1), bool)
    free[[0, -1], :] = False                          # walls
    x = np.arange(Nx + 1) * h
    src = np.zeros((Nx + 1, Ny + 1), complex)
    j0 = Ny // 2
    src[:, j0] = np.sin(np.pi * x / a) / h
    u = fdfd2d.solve(k0, h, e, one, one, src, free, n_pml=(0, n_pml))
    return x, np.arange(Ny + 1) * h, u, j0


def test_operator_is_symmetric_without_pml():
    """Without PML the discrete operator must be a symmetric matrix, as the continuous one is self-adjoint.

    Random materials on a 6 x 5 grid: symmetry comes from writing the operator as -G^T A G, so it
    holds for any averaged coefficients, not only for uniform ones.
    """
    rng = np.random.default_rng(1)
    e = rng.uniform(1, 3, (6, 5)) + 0j
    ax = rng.uniform(0.5, 2, (6, 5)) + 0j
    ay = rng.uniform(0.5, 2, (6, 5)) + 0j
    A, _ = fdfd2d.assemble(10.0, 0.1, e, ax, ay)
    assert abs(A - A.T).max() < 1e-9


def test_empty_guide_decays_below_cutoff():
    """Empty 24 mm guide at 5 GHz (below the 6.246 GHz cutoff), h = 0.5 mm.

    Away from the source the field must decay as exp(-alpha*y) with the TE10 alpha. The decay
    rate is measured between 20 mm and 40 mm from the source and must agree within 1 %.
    """
    f = 5.0e9
    x, y, u, j0 = straight_guide(f)
    alpha = layers.te10_alpha_Z(f, Section(24e-3))[0].real
    mid = len(x) // 2
    d = 40                                            # 20 mm from the source
    ratio = abs(u[mid, j0 + d]) / abs(u[mid, j0 + 2 * d])
    assert np.log(ratio) / (d * 0.5e-3) == pytest.approx(alpha, rel=0.01)


def test_empty_guide_propagates_above_cutoff():
    """Empty 24 mm guide at 7.5 GHz (above cutoff), h = 0.25 mm, 30 mm of PML at each end.

    The wave must travel without reflection: constant amplitude (ripple below 0.1 %, which checks
    the PML) and phase growing as exp(+i*beta*y) with the TE10 beta within 0.5 %.
    """
    f = 7.5e9
    x, y, u, j0 = straight_guide(f, h=0.25e-3, n_pml=120)
    beta = -layers.te10_alpha_Z(f, Section(24e-3))[0].imag
    mid = len(x) // 2
    k = np.arange(j0 + 40, j0 + 200)                  # outside the source region, before the PML
    amp = np.abs(u[mid, k])
    # travelling wave: constant amplitude. A reflection r from the PML would give a ripple std/mean ~ r / sqrt(2)
    assert amp.std() / amp.mean() < 1e-3
    phase = np.unwrap(np.angle(u[mid, k]))
    slope = np.polyfit(y[k], phase, 1)[0]
    assert slope == pytest.approx(beta, rel=0.005)    # forward wave exp(+i beta y)
