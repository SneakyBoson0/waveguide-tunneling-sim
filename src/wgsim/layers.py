"""Single-mode (TE10) model of a waveguide made of sections in series.

Each section is a piece of rectangular guide of width a, filled with a medium of relative
permittivity eps and diagonal relative permeability (mu_xx, mu_yy). x is the transverse
direction, y the propagation direction and E points along z.

Inside a section, the field is a sum of two exponentials

    E = A exp(-alpha*s) + B exp(+alpha*s),    H_x = (A exp(-alpha s) - B exp(+alpha s)) / Z,

with s measured from the left end of the section.
"""

from dataclasses import dataclass

import numpy as np

from .config import C0, MU0


@dataclass(frozen=True)
class Section:
    """A piece of guide. For the first and last sections the length is ignored (semi-infinite)."""
    a: float               # width, m
    length: float = 0.0    # m
    eps: complex = 1.0
    mu_xx: complex = 1.0
    mu_yy: complex = 1.0


def te10_alpha_Z(f, sec):
    """Attenuation constant alpha and wave impedance Z of the TE10 mode (Baena et al. Eq. 8).

        alpha^2 = mu_xx [ (pi/a)^2 / mu_yy - k0^2 eps ],    Z = -i omega mu0 mu_xx / alpha

    Of the two roots we take Re(alpha) > 0, so exp(-alpha s) decays to the right. When the
    mode propagates without loss alpha is imaginary, and we take alpha = -i beta with beta > 0,
    so exp(-alpha s) = exp(+i beta s) is a wave travelling to the right.
    The physics does not depend on this choice as long as alpha and Z use the same root.
    """
    w = 2 * np.pi * f
    k0 = w / C0
    alpha = np.sqrt( sec.mu_xx * ( ( np.pi / sec.a ) ** 2 / sec.mu_yy - k0**2 * sec.eps ) + 0j )
    propagating = abs( alpha.real ) <= 1e-12 * abs( alpha )
    if alpha.real < 0 or ( propagating and alpha.imag > 0 ):
        alpha = -alpha
    Z = -1j * w * MU0 * sec.mu_xx / alpha
    return alpha, Z


def cutoff_frequency(a, eps=1.0, mu=1.0):
    """First cutoff of a guide of width a filled with an isotropic medium: c / (2 a sqrt(eps mu))."""
    return C0 / ( 2 * a * np.sqrt( eps * mu ) )
