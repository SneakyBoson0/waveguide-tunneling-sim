"""M2 acceptance tests: the experimental device with the single-mode cascade (Baena Figs. 8 to 11).

All spectra use the 34.85 mm (WR-137) feeds and the lossless mu_xx of Baena Eq. (9).
"""

import numpy as np
import pytest

from wgsim import spectra

BAND = spectra.negative_mu_band()


def peaks_in_band(m, fs=np.linspace(5.40e9, 5.70e9, 6001)):
    """Refined peaks of |S21| for m cells, searched only inside the mu_xx < 0 band (50 kHz grid)."""
    return spectra.refined_peaks(fs, spectra.s21(fs, m), *BAND)


def test_matching_frequencies_m3():
    """The two perfect-tunneling conditions of Baena Eq. (6), each solved on its own for m = 3.

    Z2 = Z3 holds at 5.534 GHz and alpha2*l2 + alpha3*l3 + alpha4*l4 = 0 at 5.498 GHz, the
    values given in the paper. They are 36 MHz apart, so no frequency meets both.
    """
    f_Z, f_sum = spectra.matching_conditions(3)
    assert f_Z / 1e9 == pytest.approx(5.534, abs=3e-3)
    assert f_sum / 1e9 == pytest.approx(5.498, abs=3e-3)


def test_double_peak_m3_refined():
    """m = 3 (Baena Fig. 9): two peaks with |S21| = 1, at 5.520 and 5.593 GHz.

    Same check as test_double_peak_m3 in test_layers.py, but with the parabolic refinement,
    which also gives the peak heights.
    """
    f, s = peaks_in_band(3)
    assert f / 1e9 == pytest.approx([5.520, 5.593], abs=3e-3)
    assert s == pytest.approx([1.0, 1.0], abs=1e-3)


@pytest.mark.parametrize("m, f_peak, s_peak", [(4, 5.554, 0.791), (5, 5.577, 0.364)])
def test_only_m3_tunnels_perfectly(m, f_peak, s_peak):
    """With m = 4 or 5 cells the two conditions cannot be met at nearby frequencies.

    Only one maximum is left, below 1: 0.791 at 5.554 GHz for m = 4 and 0.364 at 5.577 GHz
    for m = 5 (Baena Figs. 10 and 11).
    """
    f, s = peaks_in_band(m)
    k = np.argmax(s)
    assert f[k] / 1e9 == pytest.approx(f_peak, abs=3e-3)
    assert s[k] == pytest.approx(s_peak, abs=3e-3)


@pytest.mark.parametrize("m, n_peaks", [(3.3, 2), (3.4, 1)])
def test_double_peak_merges_between_3p3d_and_3p4d(m, n_peaks):
    """As l3 grows the two peaks approach each other and merge between l3 = 3.3d and 3.4d.

    m is allowed to be fractional here: it only sets l3 = m*d, with l2 + l3 + l4 = 60 mm.
    Only maxima above 0.5 are counted.
    """
    fs = np.linspace(5.40e9, 5.70e9, 6001)
    f, _ = spectra.refined_peaks(fs, spectra.s21(fs, m), *BAND, threshold=0.5)
    assert len(f) == n_peaks


def test_grid_through_f0_is_safe():
    """Frequencies exactly at f0 (mu_xx infinite) and f0 + df (mu_xx = 0) must not give inf or nan.

    s21 nudges them by 1 kHz. Underflow is allowed: next to f0, alpha3 is huge and
    exp(-alpha3*l3) simply goes to 0.
    """
    with np.errstate(divide="raise", invalid="raise", over="raise"):
        s = spectra.s21([5.35e9, 5.90e9])
    assert np.all(np.isfinite(s))


def test_parabolic_refinement_finds_vertex():
    """For an exact parabola the 3-point refinement must return its vertex, even between grid points.

    s = 1 - (f - 0.43)^2 on a grid of step 0.1: the vertex is at f = 0.43 with s = 1.
    """
    fs = np.linspace(0, 1, 11)
    f, s = spectra.refined_peaks(fs, 1 - ( fs - 0.43 ) ** 2)
    assert f[0] == pytest.approx(0.43) and s[0] == pytest.approx(1.0)


def test_refine_extremum():
    """Bounded search for the maximum of an expensive function, used for the FDFD peaks.

    For a parabola with its top at 5.5123 GHz, starting 2.3 MHz away with a 5 MHz window, the
    search must find the top within 20 kHz and the value 1.
    """
    f, v = spectra.refine_extremum(lambda f: -( f - 5.5123e9 ) ** 2 / 1e18 + 1, 5.51e9, 5e6)
    assert f == pytest.approx(5.5123e9, abs=20e3) and v == pytest.approx(1.0)
