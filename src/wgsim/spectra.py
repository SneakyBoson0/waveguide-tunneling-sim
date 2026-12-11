"""Transmission spectra of the experimental device and the features we compare with the paper."""

import numpy as np
from scipy.optimize import brentq

from . import layers
from .config import EXPERIMENT
from .devices import experiment_device


def s21(fs, m=3, p=EXPERIMENT, gamma=0.0):
    """|T| of the single-mode cascade at each frequency in fs.

    Without damping mu_xx is infinite at f0 and zero at f0 + df (then alpha3 = Z3 = 0), so a
    frequency within 1 kHz of either is moved up by 1 kHz. Round grids hit them exactly.
    """
    fs = np.asarray(fs, float)
    for f_bad in negative_mu_band(p):
        fs = np.where(np.abs( fs - f_bad ) < 1e3, fs + 1e3, fs)
    return np.array([abs( layers.transmission(f, experiment_device(f, m, p, gamma))[0] ) for f in fs])


def refined_peaks(fs, s, f_min=None, f_max=None, threshold=0.0):
    """Local maxima of s(fs) above threshold, each refined with a parabola through 3 points.

    Returns (f_peak, s_peak) arrays. f_min and f_max restrict the search, e.g. to the
    mu_xx < 0 band, which also skips the dense resonances just below f0.
    """
    fs, s = np.asarray(fs), np.asarray(s)
    i = np.arange(1, len(s) - 1)
    i = i[( s[i] > s[i - 1] ) & ( s[i] >= s[i + 1] ) & ( s[i] > threshold )]
    if f_min is not None:
        i = i[fs[i] >= f_min]
    if f_max is not None:
        i = i[fs[i] <= f_max]
    df = fs[1] - fs[0]
    y0, y1, y2 = s[i - 1], s[i], s[i + 1]
    shift = 0.5 * ( y0 - y2 ) / ( y0 - 2 * y1 + y2 )          # vertex of the parabola, in grid steps
    return fs[i] + shift * df, y1 - 0.25 * ( y0 - y2 ) * shift


def negative_mu_band(p=EXPERIMENT):
    """(f0, f0 + df): where mu_xx < 0."""
    return p.f0, p.f0 + p.df


def _mode(f, sec):
    return layers.te10_alpha_Z(f, sec)


def matching_conditions(m=3, p=EXPERIMENT):
    """Frequencies where each perfect-tunneling condition (Baena Eq. 6) holds, inside the mu < 0 band.

    Z2 = Z3 and alpha2 l2 + alpha3 l3 + alpha4 l4 = 0 both need alpha3 on the growing branch
    (alpha3 -> -alpha3, Z3 -> -Z3). With the default decaying branch they read
    Z2 + Z3 = 0 and alpha2 (l2 + l4) - alpha3 l3 = 0, which is what we solve here.
    Returns (f_impedance, f_exponent) in Hz.
    """
    def parts(f):
        secs = experiment_device(f, m, p)
        (a2, Z2), (a3, Z3) = _mode(f, secs[1]), _mode(f, secs[2])
        return a2, Z2, a3, Z3, secs

    def g_Z(f):
        _, Z2, _, Z3, _ = parts(f)
        return ( Z2 + Z3 ).imag            # both impedances are imaginary in cutoff

    def g_sum(f):
        a2, _, a3, _, s = parts(f)
        return ( a2 * ( s[1].length + s[3].length ) - a3 * s[2].length ).real

    lo, hi = negative_mu_band(p)
    grid = np.linspace(lo + 1e6, hi - 1e6, 2001)
    roots = []
    for g in (g_Z, g_sum):
        v = np.array([g(f) for f in grid])
        k = np.nonzero(np.sign( v[:-1] ) != np.sign( v[1:] ))[0]
        roots.append(brentq(g, grid[k[0]], grid[k[0] + 1], xtol=1.0))
    return tuple(roots)


def refine_extremum(fun, f_guess, half_width, kind="max", tol=20e3):
    """Frequency and value of the local maximum (or minimum) of fun(f) within f_guess +- half_width.

    Bounded Brent search; use it when each evaluation is expensive (FDFD), instead of a fine sweep.
    """
    from scipy.optimize import minimize_scalar
    sign = -1.0 if kind == "max" else 1.0
    r = minimize_scalar(lambda f: sign * fun(f), bounds=(f_guess - half_width, f_guess + half_width),
                        method="bounded", options={"xatol": tol})
    return r.x, sign * r.fun
