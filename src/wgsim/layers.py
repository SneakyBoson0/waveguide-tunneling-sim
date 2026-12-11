"""Single-mode (TE10) model of a waveguide made of sections in series.

Each section is a piece of rectangular guide of width a, filled with a medium of relative
permittivity eps and diagonal relative permeability (mu_xx, mu_yy). x is the transverse
direction, y the propagation direction and E points along z.

Inside a section, the field is a sum of two exponentials

    E = A exp(-alpha*s) + B exp(+alpha*s),    H_x = (A exp(-alpha s) - B exp(+alpha s)) / Z,

with s measured from the left end of the section.
"""

from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from .config import C0, MU0


@dataclass(frozen=True)
class Section:
    """A piece of guide. For the first and last sections the length is ignored (semi-infinite)."""
    a: float               # width [ m ]
    length: float = 0.0    # [ m ]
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


def _interface(r, gamma_next):
    """Interface between section i (left) and j (right), with r = Z_i / Z_j.

    Continuity of E and H_x gives, for the forward and backward amplitudes a, b at the right
    end of i and A, B at the left end of j,
        a = (A (1 + r) + B (1 - r)) / 2,    b = (A (1 - r) + B (1 + r)) / 2.
    With gamma_next = B / A this returns b / a and A / a.
    """
    den = (1 + r) + (1 - r) * gamma_next
    return ((1 - r) + (1 + r) * gamma_next) / den, 2 / den


class Cascade(NamedTuple):
    """Result of solve(): per-section arrays, index i = section i."""
    A: np.ndarray            # coefficient of exp(-alpha*s) at the left end
    B: np.ndarray            # coefficient of exp(+alpha*s) at the left end
    gamma_right: np.ndarray  # backward / forward ratio at the right end
    alpha: np.ndarray
    Z: np.ndarray


def solve(f, sections):
    """Amplitudes (A_i, B_i) in every section for a unit wave incident from the left.

    A_i and B_i are the coefficients of exp(-alpha*s) and exp(+alpha*s) at the left end of
    section i (for the first section, at its right end, which is the first interface).
    The first section holds (1, R) and the last (T, 0).

    Instead of multiplying transfer matrices, which contain exp(+alpha*l) and overflow for
    long sections in cutoff, we carry the ratio gamma = B / A from right to left and then
    the forward amplitude from left to right. Only exp(-alpha*l), with |exp(-alpha l)| <= 1,
    appears, so the cascade is stable for any length.

    Returns a Cascade.
    """
    n = len(sections)
    P = [te10_alpha_Z(f, s) for s in sections]
    decay = [np.exp(-P[i][0] * sections[i].length) for i in range(n)]

    # Right-to-left sweep: gamma_left[i] = B_i / A_i at the left end of section i.
    gamma_left = np.zeros(n, complex)
    gamma_right = np.zeros(n, complex)     # b / a at the right end of section i
    trans = np.zeros(n, complex)           # A_{i+1} / a_i across the interface
    for i in range(n - 2, -1, -1):
        r = P[i][1] / P[i + 1][1]
        gamma_right[i], trans[i] = _interface(r, gamma_left[i + 1])
        # inside section i: b = B exp(+alpha*l), a = A exp(-alpha*l)  ->  B/A = (b/a) exp(-2*alpha*l)
        gamma_left[i] = gamma_right[i] * decay[i] ** 2 if i > 0 else gamma_right[i]

    # Left-to-right sweep for the forward amplitudes.
    A = np.zeros(n, complex)
    A[0] = 1.0
    a_right = 1.0                           # forward amplitude at the first interface
    for i in range(n - 1):
        A[i + 1] = trans[i] * a_right
        a_right = A[i + 1] * decay[i + 1]
    B = gamma_left * A
    # P is a list of (alpha, Z) pairs, one per section; zip(*P) transposes it
    # into one tuple of all alphas and one of all Zs, each turned into an array.
    alpha, Z = (np.array(v) for v in zip(*P))
    return Cascade(A, B, gamma_right, alpha, Z)


def transmission(f, sections):
    """Return (T, R): E-field amplitude ratios of the TE10 mode in the output and input sections.

    When input and output sections are equal, |T|^2 and |R|^2 are the power coefficients.
    """
    sol = solve(f, sections)
    return sol.A[-1], sol.B[0]


def field_profile(f, sections, y):
    """Complex E(y) on the guide axis for a unit incident wave.

    y = 0 is the first interface (start of section 2); y < 0 is the input section.
    In a finite section the backward term B exp(+alpha*s) is written as
    b exp(-alpha*(l - s)), with b its value at the right end, so nothing overflows.
    """
    y = np.asarray(y, float)
    sol = solve(f, sections)
    n = len(sections)
    edges = np.concatenate([[0.0], np.cumsum([s.length for s in sections[1:-1]])])
    E = np.zeros(y.shape, complex)

    m = y < 0                                            # input section, s = y
    E[m] = sol.A[0] * np.exp( -sol.alpha[0] * y[m] ) + sol.B[0] * np.exp( sol.alpha[0] * y[m] )

    for i in range(1, n - 1):                            # finite sections
        m = ( y >= edges[i - 1] ) & ( y < edges[i] )
        s = y[m] - edges[i - 1]
        al, l = sol.alpha[i], sections[i].length
        a_right = sol.A[i] * np.exp( -al * l )
        b_right = sol.gamma_right[i] * a_right
        E[m] = sol.A[i] * np.exp( -al * s ) + b_right * np.exp( -al * ( l - s ) )

    m = y >= edges[-1]                                   # output section, only the forward wave
    E[m] = sol.A[-1] * np.exp( -sol.alpha[-1] * ( y[m] - edges[-1] ) )
    return E


def t_slab(kx, k0, eps, mu, d, pol="TE"):
    """Transmission coefficient of a slab of thickness d for one spatial frequency kx.

        t = 1 / [ cos(beta*d) - (i/2) (p + 1/p) sin(beta*d) ]

    with beta0 = sqrt(k0^2 - kx^2) in vacuum (Im beta0 >= 0), beta = sqrt(k0^2 eps mu - kx^2)
    in the slab, and p = beta / (mu beta0) for TE (E along the line source) or
    p = beta / (eps beta0) for TM (H along the line source, Marqués and Baena Eq. 6).
    t is an even function of beta, so the root taken for beta does not matter.
    kx may be an array. Returns (t, beta0).
    """
    kx = np.asarray(kx, float)
    beta0 = np.sqrt( k0**2 - kx**2 + 0j )
    beta0 = np.where(beta0.imag < 0, -beta0, beta0)
    beta = np.sqrt( k0**2 * eps * mu - kx**2 + 0j )
    p = beta / ( ( mu if pol == "TE" else eps ) * beta0 )
    return 1.0 / ( np.cos( beta * d ) - 0.5j * ( p + 1 / p ) * np.sin( beta * d ) ), beta0
