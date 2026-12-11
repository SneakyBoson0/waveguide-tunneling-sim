"""Exact (spectral) field of a line source imaged by a slab, in units of the wavelength.

Line source at z = 0, slab between d/2 and 3d/2, image plane at z = 2d. Each plane wave
exp(i kx x) of the source spectrum i/(2 beta0) crosses the slab with t_slab(kx), so behind the slab

    E(x, z) = (1/pi) * integral_0^inf  i/(2 beta0) t(kx) exp(i beta0*(z - d)) cos(kx x) dkx.

1/beta0 is infinite at kx = k0. A change of variables removes it:
  kx = k0 sin(theta),  0 <= theta <= pi/2      ->  dkx / beta0 = d theta          (propagating waves)
  kx = k0 cosh(psi),   psi >= 0                ->  dkx / beta0 = -i d psi         (evanescent waves)
Both integrands are then smooth, so a plain trapezoidal rule works. The evanescent part is cut at
kx = kmax_over_k0 * k0, far beyond the resolution limit k_t,max ~ ln(2/delta)/d.
"""

import numpy as np

from .layers import t_slab

K0 = 2 * np.pi            # lambda = 1


def _quadrature(n_theta, n_psi, kmax_over_k0):
    theta = np.linspace(0, np.pi / 2, n_theta)
    psi = np.linspace(0, np.arccosh(kmax_over_k0), n_psi)
    return theta, psi


def field(x, z, d, eps, mu, pol="TE", slab=True, kmax_over_k0=150, n_theta=4001, n_psi=200001):
    """E(x, z) behind the slab (z >= 3d/2), or in vacuum if slab=False. x: array, z: scalar."""
    x = np.atleast_1d(np.asarray(x, float))
    theta, psi = _quadrature(n_theta, n_psi, kmax_over_k0)
    out = np.zeros(x.shape, complex)
    for kx, jac in ((K0 * np.sin( theta ), 1.0), (K0 * np.cosh( psi ), -1j)):
        b0 = np.sqrt( K0**2 - kx**2 + 0j )
        b0 = np.where(b0.imag < 0, -b0, b0)
        if slab:
            grazing = b0 == 0                          # kx = k0 exactly: p is infinite and t -> 0
            with np.errstate(divide="ignore", invalid="ignore"):
                t, _ = t_slab(kx, K0, eps, mu, d, pol)
            t = np.where(grazing, 0.0, t)
            g = t * np.exp( 1j * b0 * ( z - d ) )          # the slab replaces a vacuum thickness d
        else:
            g = np.exp( 1j * b0 * z )
        weight = 0.5j * jac * g                        # i/(2 beta0) dkx  ->  (i/2) jac dvar
        var = theta if jac == 1.0 else psi
        for k, xx in enumerate(x):
            out[k] += np.trapezoid(weight * np.cos( kx * xx ), var)
    return out / np.pi


def image(x, d, delta, pol="TE", **kw):
    """Field on the image plane z = 2d for eps = mu = -1 + i*delta."""
    m = -1 + 1j * delta
    return field(x, 2 * d, d, m, m, pol, **kw)


def fwhm(x, intensity):
    """Full width at half maximum of a profile given for x >= 0 and symmetric about x = 0."""
    I = np.asarray(intensity, float) / np.max(intensity)
    j = int(np.argmax(I < 0.5))
    if I[j] >= 0.5 or j == 0:
        return np.nan
    return 2 * np.interp(0.5, [I[j], I[j - 1]], [x[j], x[j - 1]])


def resolution_estimate(d, delta):
    """Length scale 2 pi d / ln(2/delta) of Marqués and Baena Eq. (10). Not a FWHM."""
    return 2 * np.pi * d / np.log( 2 / delta )
