"""From FDFD fields to S-parameters of the TE10 mode."""

import numpy as np

from . import fdfd2d
from .geometries import k0_of, material_maps


def te10_amplitude(G, u, y, column):
    """Projection (2/a) * integral of u(x, y) sin(pi (x - lo)/a) dx on the node row nearest to y.

    column picks the cell column whose walls (lo, hi) define the guide there. The projection
    removes the higher-order modes excited at the steps (they are orthogonal to sin(pi x / a)).
    """
    j = int(round( y / G.h ))
    x = G.x_nodes
    lo, hi = G.lo[column], G.hi[column]
    a = hi - lo
    profile = np.where(( x > lo ) & ( x < hi ), np.sin( np.pi * ( x - lo ) / a ), 0.0)
    return 2 / a * np.trapezoid(u[:, j] * profile, x)


def _run(G, f, all_feed):
    e, ax, ay, free = material_maps(G, f, all_feed)
    x = G.x_nodes
    lo, hi = G.lo[0], G.hi[0]
    j = int(round( G.y_source / G.h ))
    src = np.zeros(free.shape, complex)
    src[:, j] = np.sin( np.pi * ( x - lo ) / ( hi - lo ) ) * free[:, j] / G.h
    return fdfd2d.solve(k0_of(f), G.h, e, ax, ay, src, free, n_pml=(0, G.n_pml))


def s_parameters(G, f, return_field=False):
    """(S11, S21) of the TE10 mode, both feeds assumed equal.

    Two solves: the device, and a reference with the input feed everywhere. In the reference the
    monitors see only the incident wave. S21 = output amplitude / reference amplitude at the same
    point; S11 = (device - reference) / reference at the input monitor.
    """
    u = _run(G, f, all_feed=False)
    u_ref = _run(G, f, all_feed=True)
    last = len(G.lo) - 1
    a_out, a_out_ref = te10_amplitude(G, u, G.y_out, last), te10_amplitude(G, u_ref, G.y_out, 0)
    a_in, a_in_ref = te10_amplitude(G, u, G.y_in, 0), te10_amplitude(G, u_ref, G.y_in, 0)
    S = (( a_in - a_in_ref ) / a_in_ref, a_out / a_out_ref)
    return (S, u) if return_field else S


def lens_field(G, pml_strength=40.0):
    """FDFD field of a LensGrid (TE: E along the line source; x first index, z second). lambda = 1."""
    k0 = 2 * np.pi
    return fdfd2d.solve(k0, G.h, G.eps, G.inv_mu, G.inv_mu, G.source,
                        n_pml=(G.n_pml, G.n_pml), pml_strength=pml_strength)
