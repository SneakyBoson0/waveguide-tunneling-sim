"""Section lists for the devices of Baena et al., ready for layers.transmission."""

from . import materials as M
from .config import EXPERIMENT, IDEAL
from .layers import Section


def ideal_device(m3, p=IDEAL, l4=None):
    """Fig. 2a: feeds with eps_feed, empty l2, section 3 with eps = mu = m3, empty l4.

    l4 = None uses p.l4; l4 = float('inf') makes section 4 semi-infinite (Fig. 2b).
    """
    l4 = p.l4 if l4 is None else l4
    head = [Section(p.a, eps=p.eps_feed), Section(p.a, p.l2), Section(p.a, p.l3, m3, m3, m3)]
    if l4 == float("inf"):
        return head + [Section(p.a)]
    return head + [Section(p.a, l4), Section(p.a, eps=p.eps_feed)]


def experiment_device(f, m=3, p=EXPERIMENT, gamma=0.0):
    """Measured device at frequency f: empty feeds of width a_feed, then l2, m cells of
    metamaterial, l4 in the 24 mm guide. In this single-mode model the width step only
    changes the impedance; the 2D model (M3) includes it properly."""
    l2, l3, l4 = p.lengths(m)
    mu = M.mu_xx_lorentz(f, p.f0, p.df, gamma)
    return [Section(p.a_feed), Section(p.a, l2), Section(p.a, l3, p.eps_mtm, mu),
            Section(p.a, l4), Section(p.a_feed)]


def experiment_device_2d(m=3, p=EXPERIMENT, steps=True, feed_eps=1.0, gamma=0.0):
    """Section dicts of the measured device for the FDFD grid (wgsim.geometries.waveguide).

    mu_xx is a function of f. steps=False makes the feeds as narrow as the central guide; then the
    problem is separable and must agree with the cascade (with feed_eps > 1 so the feeds propagate).
    """
    l2, l3, l4 = p.lengths(m)
    feed = dict(width=p.a_feed if steps else p.a, length=0.0, eps=feed_eps, mu_xx=1.0, mu_yy=1.0)
    empty = dict(width=p.a, eps=1.0, mu_xx=1.0, mu_yy=1.0)
    mtm = dict(width=p.a, length=l3, eps=p.eps_mtm, mu_yy=1.0,
               mu_xx=lambda f: M.mu_xx_lorentz(f, p.f0, p.df, gamma))
    return [feed, {**empty, "length": l2}, mtm, {**empty, "length": l4}, feed]
