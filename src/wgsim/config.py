"""Physical constants and the three parameter sets used to replicate tha papers' results.

All lengths are in meters and all frequencies in hertz, except for the lens, which is
written in units of the free-space wavelength (lambda = 1) following the convention of 
the paper.
"""

from dataclasses import dataclass

import numpy as np

# Physical constants (SI)
C0 = 299_792_458.0                # speed of light in vacuum [ m/s ]
MU0 = 4e-7 * np.pi                # vacuum permeability [ H/m ]
EPS0 = 1.0 / ( MU0 * C0**2 )        # vacuum permittivity [ F/m ]
Z0 = np.sqrt( MU0 / EPS0 )          # vacuum wave impedance [ ohm ]


@dataclass(frozen=True)
class BaenaIdeal:
    """Ideal device of Baena et al., Fig. 2a.

    Five sections of a 24 mm guide: a dielectric-filled feed (eps = 2), an empty section of
    length l2, a section of length l3 with eps = mu = -1, an empty section of length l4 and an
    output feed equal to the input one.
    """
    a: float = 24e-3          # guide width
    l2: float = 15e-3         # 15 mm  
    l3: float = 30e-3         # 30 mm  
    l4: float = 15e-3         # 15 mm 
    eps_feed: float = 2.0
    f: float = 5e9            # operating frequency


@dataclass(frozen=True)
class BaenaExperiment:
    """Experimental device of Baena et al. (measured prototype).

    Empty feed guides of width a_feed, a central guide of width a and total length
    total_length, with m metamaterial cells of size d in the middle.
    """
    a_feed: float = 34.85e-3     # WR-137 is 34.85 mm; the paper draws 35 mm but also labels WR-137
    a: float = 24e-3
    d: float = 6e-3           # unit cell size
    total_length: float = 60e-3
    eps_mtm: float = 1.844    # effective permittivity of the metamaterial
    f0: float = 5.35e9        # resonance of mu_xx, Baena Eq. (9)
    df: float = 0.55e9        # width of the negative-mu band, Baena Eq. (9)

    def lengths(self, m):
        """Return (l2, l3, l4) for a metamaterial section of m cells (m may be fractional)."""
        l3 = m * self.d
        side = ( self.total_length - l3 ) / 2
        return side, l3, side


@dataclass(frozen=True)
class Lens:
    """Slab lens of Marqués and Baena, in units of the wavelength.

    Line source at z = 0, slab between d/2 and 3d/2, image plane at z = 2d.
    """
    wavelength: float = 1.0
    d: float = 0.3
    deltas: tuple = (0.1, 0.01, 0.001)   # loss levels, eps = mu = -1 + i*delta (Complex Values)

    @property
    def k0(self):
        return 2 * np.pi / self.wavelength


IDEAL = BaenaIdeal()
EXPERIMENT = BaenaExperiment()
LENS = Lens()
