"""Material models. Convention exp(-i omega t): losses give positive imaginary parts."""

from .config import EXPERIMENT


def mu_xx_lorentz(f, f0=EXPERIMENT.f0, df=EXPERIMENT.df, gamma=0.0):
    """Relative permeability (thus we can just ignore the factor mu_0) mu_xx of the split-ring medium,
    Baena et al. Eq. (9), obtained by assuming a lossless Drude-Lorentz model for the transverse permeability
    of the metamaterial

        mu_xx = 1 + df (2 f0 + df) / (f0^2 - f^2 - i gamma f)

    mu_xx diverges at f0 when gamma = 0 and crosses zero at f0 + df, so it is negative
    between f0 and f0 + df. The factor gamma (Hz) is an optional damping that is not in the paper.
    Works with scalars and numpy arrays.
    """
    return 1.0 + df * ( 2 * f0 + df ) / ( f0**2 - f**2 - 1j * gamma * f )


def lossy_lhm(delta):
    """Relative eps (or mu) of a lossy left-handed medium: -1 + i*delta."""
    return -1.0 + 1j * delta
