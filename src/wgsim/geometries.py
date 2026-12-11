"""Grids for the FDFD solver: the waveguide seen from the top (H-plane).

x is transverse (0 .. W, W the widest section), y is the propagation direction. The input and
output feeds get a length L_feed plus a PML of length L_pml.

Metal walls must sit on grid nodes, so every width is rounded to a whole number of cells and each
section is centred to within half a cell. With h = 0.25 mm the 24 mm guide is exact (96 cells), but
the 34.85 mm feed becomes 139 cells = 34.75 mm. The error is at most h/2 and goes to zero with h;
G.widths gives the widths actually used. h = 0.4, 0.2 and 0.1 mm all give a 34.8 mm feed, which keeps
the geometry fixed in a convergence study.
"""

from dataclasses import dataclass

import numpy as np

from .config import C0


@dataclass
class WaveguideGrid:
    sections: list          # dicts: width, length, eps, mu_xx, mu_yy (numbers or functions of f)
    h: float
    W: float
    lo: np.ndarray          # lower wall of the guide in each cell column, shape (Ny,)
    hi: np.ndarray          # upper wall
    section_of_column: np.ndarray
    n_pml: int
    y_source: float
    y_in: float             # monitor between source and device (for S11)
    y_out: float            # monitor in the output feed (for S21)

    @property
    def shape(self):
        return int(round( self.W / self.h )), len(self.lo)

    @property
    def widths(self):
        """Width of each section as built on the grid (a whole number of cells)."""
        return [float( ( self.hi - self.lo )[self.section_of_column == k][0] ) for k in range(len(self.sections))]

    @property
    def x_nodes(self):
        return np.arange(self.shape[0] + 1) * self.h


def waveguide(sections, h, L_feed=60e-3, L_pml=30e-3):
    """Build the grid. First and last sections are the feeds; their 'length' is ignored."""
    n_w = np.array([int(round( s["width"] / h )) for s in sections])     # widths in cells
    n_W = n_w.max()
    W = n_W * h
    lengths = [L_pml + L_feed] + [s["length"] for s in sections[1:-1]] + [L_feed + L_pml]
    Ny = int(round( sum(lengths) / h ))
    y_cells = ( np.arange(Ny) + 0.5 ) * h
    edges = np.cumsum([0.0] + lengths)
    sec = np.clip(np.searchsorted(edges, y_cells, side="right") - 1, 0, len(sections) - 1)
    lo = ( ( n_W - n_w[sec] ) // 2 ) * h                                   # walls on nodes
    widths = n_w[sec] * h
    return WaveguideGrid(sections, h, W, lo, lo + widths, sec, int(round( L_pml / h )),
                         y_source=L_pml + 0.25 * L_feed, y_in=L_pml + 0.6 * L_feed,
                         y_out=sum(lengths) - L_pml - 0.25 * L_feed)


def material_maps(G, f, all_feed=False):
    """Cell arrays (e, a_x, a_y) and the mask of free nodes at frequency f.

    all_feed=True fills the whole guide with the input feed (same width and medium everywhere):
    the reference run used to normalize S21 and S11.
    """
    Nx, Ny = G.shape
    sec = np.zeros_like(G.section_of_column) if all_feed else G.section_of_column
    lo = np.full(Ny, G.lo[0]) if all_feed else G.lo
    hi = np.full(Ny, G.hi[0]) if all_feed else G.hi

    def value(key):
        v = [G.sections[k][key] for k in range(len(G.sections))]
        v = np.array([x(f) if callable(x) else x for x in v], complex)
        return np.repeat(v[sec][None, :], Nx, axis=0)

    e, ax, ay = value("eps"), 1 / value("mu_yy"), 1 / value("mu_xx")
    # a node is free if it lies strictly inside the guide in both cell columns next to it,
    # which also handles the metal faces of the width steps
    lo_n = np.maximum(np.r_[lo[0], lo], np.r_[lo, lo[-1]])
    hi_n = np.minimum(np.r_[hi[0], hi], np.r_[hi, hi[-1]])
    x = G.x_nodes[:, None]
    free = ( x > lo_n[None, :] + 1e-12 ) & ( x < hi_n[None, :] - 1e-12 )
    return e, ax, ay, free


def k0_of(f):
    return 2 * np.pi * f / C0


@dataclass
class LensGrid:
    h: float
    coords: np.ndarray      # node coordinates, the same along x and z (centred on the source)
    eps: np.ndarray         # cell maps, shape (N, N)
    inv_mu: np.ndarray
    source: np.ndarray      # node array
    n_pml: int
    gap_to_pml: float       # distance from the slab's lateral end to the PML


def lens(d, delta, h=0.01, L=3.0, L_pml=0.4, slab_half_width=1.2):
    """Square grid of interior side L (wavelengths) plus a PML of thickness L_pml on every side.

    Line source at the centre node (z = 0), slab of eps = mu = -1 + i*delta for d/2 < z < 3d/2 and
    |x| < slab_half_width. A left-handed slab must not reach the PML: it should end at least
    0.3 wavelengths before it (gap_to_pml).
    """
    n_pml = int(round( L_pml / h ))
    N = int(round( L / h )) + 2 * n_pml
    coords = ( np.arange(N + 1) - N / 2 ) * h
    c = 0.5 * ( coords[1:] + coords[:-1] )                       # cell centres
    in_slab = ( np.abs( c )[:, None] < slab_half_width ) & (( c > d / 2 ) & ( c < 1.5 * d ))[None, :]
    m = -1 + 1j * delta
    eps = np.where(in_slab, m, 1.0 + 0j)
    inv_mu = np.where(in_slab, 1 / m, 1.0 + 0j)
    source = np.zeros((N + 1, N + 1), complex)
    source[N // 2, N // 2] = 1 / h**2                          # unit line source: u = (i/4) H0(k0*r) in vacuum
    return LensGrid(h, coords, eps, inv_mu, source, n_pml, L / 2 - slab_half_width)
