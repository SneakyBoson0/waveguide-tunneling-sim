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


# ---- Waveguide device: FDFD against the cascade ----

from wgsim import devices, extraction, geometries


def test_walls_sit_on_grid_nodes():
    """Metal walls must fall on grid nodes, otherwise the guide is effectively wider than intended.

    At h = 0.25 mm the 24 mm sections are exactly 96 cells wide, and the 34.85 mm feed is rounded
    to the nearest whole number of cells (34.75 mm). Every wall position is a multiple of h.
    """
    h = 0.25e-3
    G = geometries.waveguide(devices.experiment_device_2d(), h)
    assert G.widths[1:4] == pytest.approx([24e-3] * 3, abs=1e-12)
    assert G.widths[0] == pytest.approx(34.75e-3, abs=1e-12)
    for wall in (G.lo, G.hi):
        assert np.allclose(wall / h, np.round(wall / h), atol=1e-9)


@pytest.mark.slow
def test_fdfd_matches_cascade_without_steps():
    """Without width steps (all sections 24 mm, feeds filled with eps = 2) the problem is separable.

    Only the TE10 mode is excited, so FDFD must give the same |S21| as the single-mode cascade at
    5.50, 5.55 and 5.60 GHz, within 0.005 (measured difference about 0.001).
    """
    G = geometries.waveguide(devices.experiment_device_2d(steps=False, feed_eps=2.0), h=0.25e-3)
    for f in (5.50e9, 5.55e9, 5.60e9):
        secs = devices.experiment_device(f)
        secs = [Section(24e-3, eps=2.0)] + secs[1:-1] + [Section(24e-3, eps=2.0)]
        T = abs(layers.transmission(f, secs)[0])
        assert abs(abs(extraction.s_parameters(G, f)[1]) - T) < 0.005


@pytest.mark.slow
@pytest.mark.parametrize("f", [5.52e9, 5.56e9])
def test_energy_balance_with_steps(f):
    """With the real width steps and no losses, |S11|^2 + |S21|^2 = 1 for the TE10 mode.

    The higher-order modes excited at the steps are evanescent in every section, so no power
    leaves in them. Tolerance 1e-4 (measured about 1e-6), on a coarse h = 0.5 mm grid.
    """
    G = geometries.waveguide(devices.experiment_device_2d(), h=0.5e-3)
    S11, S21 = extraction.s_parameters(G, f)
    assert abs(S11) ** 2 + abs(S21) ** 2 == pytest.approx(1.0, abs=1e-4)
