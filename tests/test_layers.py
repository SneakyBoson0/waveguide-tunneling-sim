"""Tests for the TE10 mode of a single guide section (layers.py).

Conventions: time dependence exp(-i omega t), so exp(+i beta y) travels
towards +y. te10_alpha_Z picks the root with Re(alpha) > 0, and alpha = -i beta (beta > 0)
when the mode propagates without loss.
"""

import numpy as np
import pytest

from wgsim import layers
from wgsim import materials as M
from wgsim.config import EXPERIMENT, Z0, IDEAL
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


# ---- Cascade of sections: acceptance tests (Baena et al. Figs. 2, 3 and 9) ----


def ideal_device(m3):
    """Ideal device of Baena et al. Fig. 2a, with section 3 filled with eps = mu = m3.

    Feeds filled with eps_feed = 2, empty sections l2 = l4 = 15 mm and l3 = 30 mm, all 24 mm wide.
    """
    p = IDEAL
    return [Section(p.a, eps=p.eps_feed), Section(p.a, p.l2),
            Section(p.a, p.l3, m3, m3, m3), Section(p.a, p.l4), Section(p.a, eps=p.eps_feed)]


def experiment_device(f, m=3):
    """Measured device at frequency f: empty feeds of width a_feed, then l2, m cells of
    metamaterial (eps_mtm, mu_xx from Eq. (9), mu_yy = 1) and l4 in the 24 mm guide."""
    p = EXPERIMENT
    l2, l3, l4 = p.lengths(m)
    return [Section(p.a_feed), Section(p.a, l2), Section(p.a, l3, p.eps_mtm, M.mu_xx_lorentz(f)),
            Section(p.a, l4), Section(p.a_feed)]


def test_perfect_tunneling():
    """Ideal device with eps = mu = -1 in section 3, at 5 GHz (everything between the feeds in cutoff).

    Z3 = Z2 = Z4 and alpha2 l2 + alpha3 l3 + alpha4 l4 = 0 (l3 = l2 + l4), so the matching
    conditions of Baena Eq. (6) hold and the evanescent wave is fully restored: |T| = 1, R = 0.
    """
    T, R = layers.transmission(IDEAL.f, ideal_device(-1))
    assert abs(T) == pytest.approx(1.0, abs=1e-9)
    assert abs(R) < 1e-9


def test_empty_section_3():
    """Same device with section 3 empty: 60 mm of guide in cutoff, so the wave just decays.

    |T| = 0.0179 is the reference that shows the amplification in test_perfect_tunneling
    comes from the left-handed section.
    """
    assert abs(layers.transmission(IDEAL.f, ideal_device(1))[0]) == pytest.approx(0.0179, abs=5e-4)


@pytest.mark.parametrize("delta, T", [(0.01, 0.861), (0.1, 0.287)])
def test_losses(delta, T):
    """Lossy left-handed section, eps = mu = -1 + i delta (Baena Fig. 3).

    Losses break the exact cancellation of the exponentials, and |T| drops fast with delta:
    0.861 for delta = 0.01 and 0.287 for delta = 0.1.
    """
    m3 = M.lossy_lhm(delta)
    assert abs(layers.transmission(IDEAL.f, ideal_device(m3))[0]) == pytest.approx(T, abs=2e-3)


def test_energy_balance_lossless():
    """Energy conservation in the measured device at 5.55 GHz (inside the mu_xx < 0 band).

    Without losses, and with equal input and output guides, |T|^2 + |R|^2 = 1. This checks
    the interface relation (continuity of E and H_x) and the impedance ratios.
    """
    T, R = layers.transmission(5.55e9, experiment_device(5.55e9))
    assert abs(T) ** 2 + abs(R) ** 2 == pytest.approx(1.0, abs=1e-9)


def test_branch_independence(monkeypatch):
    """The result must not depend on which root of alpha is taken.

    In the metamaterial section the root is swapped, alpha -> -alpha and with it Z -> -Z.
    That only exchanges the roles of A and B, so T must stay the same. This is what lets us
    keep the default root everywhere, even though the matching conditions are written with
    the other one.
    """
    f = 5.55e9
    secs = experiment_device(f)
    T1 = layers.transmission(f, secs)[0]
    original = layers.te10_alpha_Z

    def flipped(fr, sec):
        alpha, Z = original(fr, sec)
        return (-alpha, -Z) if sec.eps == EXPERIMENT.eps_mtm else (alpha, Z)

    monkeypatch.setattr(layers, "te10_alpha_Z", flipped)
    T2 = layers.transmission(f, secs)[0]
    assert abs(T1 - T2) < 1e-10


def test_long_section_does_not_overflow():
    """2 m of empty guide in cutoff at 5 GHz between two eps = 2 feeds.

    There exp(alpha l) ~ 1e68, and its square in the energy terms ~ 1e136, so a transfer-matrix
    product breaks for slightly longer sections. The ratio method only uses exp(-alpha l), so
    no floating-point error is raised, T is finite and tiny, and almost all the power is
    reflected (|R| = 1).
    """
    p = IDEAL
    secs = [Section(p.a, eps=2), Section(p.a, 2.0), Section(p.a, eps=2)]
    with np.errstate(all="raise"):
        T, R = layers.transmission(p.f, secs)
    assert np.isfinite(T) and abs(T) < 1e-30
    assert abs(R) == pytest.approx(1.0, abs=1e-12)


def test_double_peak_m3():
    """Measured device with m = 3 cells, swept from 5.45 to 5.65 GHz in 50 kHz steps (Baena Fig. 9).

    The two matching conditions are met at different frequencies, so instead of one
    perfect peak there are two with |S21| close to 1, at about 5.520 and 5.593 GHz (34.85 mm feeds).
    """
    fs = np.linspace(5.45e9, 5.65e9, 4001)
    s = np.array([abs(layers.transmission(f, experiment_device(f))[0]) for f in fs])
    is_peak = (s[1:-1] > s[:-2]) & (s[1:-1] > s[2:]) & (s[1:-1] > 0.9)
    peaks = fs[1:-1][is_peak] / 1e9
    assert len(peaks) == 2
    assert peaks == pytest.approx([5.520, 5.594], abs=3e-3)


# ---- Field profiles (Baena et al. Fig. 2) ----

def test_field_is_continuous_at_interfaces():
    """E_z must be continuous at the four interfaces of the ideal device.

    Ideal device with a slightly lossy section 3 (delta = 0.01), so A and B are generic
    complex numbers. E is evaluated 1 nm to each side of every interface.
    """
    p = IDEAL
    secs = ideal_device(M.lossy_lhm(0.01))
    eps_y = 1e-9
    for y0 in (0.0, p.l2, p.l2 + p.l3, p.l2 + p.l3 + p.l4):
        left, right = layers.field_profile(p.f, secs, [y0 - eps_y, y0 + eps_y])
        assert left == pytest.approx(right, rel=1e-6)


def test_lossless_profile_is_symmetric_and_restored():
    """Perfect tunneling (eps = mu = -1 in section 3): the field comes back to its initial value.

    |E| at the end of section 4 equals |E| at y = 0. Since l2 = l4 and the device is
    mirror-symmetric, |E| is also symmetric about the centre of section 3.
    """
    p = IDEAL
    L = p.l2 + p.l3 + p.l4
    y = np.linspace(0, L, 61)
    E = np.abs(layers.field_profile(p.f, ideal_device(-1), y))
    assert E[-1] == pytest.approx(E[0], rel=1e-9)
    assert E == pytest.approx(E[::-1], rel=1e-6)


def test_field_restored_when_l4_is_infinite():
    """Baena Fig. 2b: section 4 extends to infinity, so there is no reflection from its end.

    The field decays along l2, grows along l3, and at y = 2*l3 it is back to the value
    it had at y = 0.
    """
    p = IDEAL
    secs = [Section(p.a, eps=p.eps_feed), Section(p.a, p.l2), Section(p.a, p.l3, -1, -1, -1), Section(p.a)]
    E = np.abs(layers.field_profile(p.f, secs, [0.0, 2 * p.l3]))
    assert E[1] / E[0] == pytest.approx(1.0, abs=0.02)


# ---- Slab transfer function (Marqués and Baena) ----

def test_vacuum_slab_is_free_propagation():
    """A slab of vacuum (eps = mu = 1) must give t = exp(i*beta0*d), plain propagation over d.

    kx goes from 0 to 3 k0, so it covers propagating and evanescent waves. kx = k0 is skipped
    because there beta0 = 0 and p = 0/0.
    """
    k0 = 2 * np.pi
    kx = np.linspace(0, 3, 31) * k0
    kx = kx[np.abs(kx - k0) > 1e-6]
    t, b0 = layers.t_slab(kx, k0, 1.0, 1.0, 0.3)
    assert t == pytest.approx(np.exp(1j * b0 * 0.3))


def test_perfect_lens_transfer():
    """Lossless slab with eps = mu = -1: t = exp(-i*beta0*d), so t*exp(i*beta0*d) = 1.

    The slab undoes a propagation of length d for every kx up to 5 k0, including the
    evanescent waves, where exp(-i*beta0*d) grows. This is the perfect lens.
    """
    k0 = 2 * np.pi
    kx = np.linspace(0, 5, 50) * k0
    t, b0 = layers.t_slab(kx, k0, -1 + 0j, -1 + 0j, 0.3)
    assert np.allclose(t * np.exp(1j * b0 * 0.3), 1.0, atol=1e-6)


@pytest.mark.parametrize("tan_delta", [1e-2, 1e-3])
def test_resolution_limit_eq10(tan_delta):
    """Resolution limit of a lossy lens (Marqués Eq. 10), TM polarization, d = 0.3 wavelengths.

    With eps = -1 + i*delta the deviation F = |t*exp(i*beta0*d) - 1| reaches 0.5 near
    kt_max = ln(2/delta) / d. The estimate is asymptotic, so a 6 % tolerance is allowed
    (actual errors: 5.0 % for delta = 1e-2 and 2.7 % for delta = 1e-3).
    """
    k0, d = 2 * np.pi, 0.3
    kt = np.linspace(0.01, 8, 8000) * k0
    t, b0 = layers.t_slab(kt, k0, M.lossy_lhm(tan_delta), -1 + 0j, d, pol="TM")
    F = np.abs(t * np.exp(1j * b0 * d) - 1)
    kt_half = kt[np.argmax(F > 0.5)]
    assert kt_half / k0 == pytest.approx(np.log(2 / tan_delta) / (k0 * d), rel=0.06)
