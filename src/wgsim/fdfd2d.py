"""2D finite-difference frequency-domain (FDFD) solver for

    d/dx( a_x du/dx ) + d/dy( a_y du/dy ) + k0^2 e u = -q

on a uniform grid of step h. Waveguide top view: u = E_z, a_x = 1/mu_yy, a_y = 1/mu_xx, e = eps.
Lens cross-section: u = E_y, a_x = 1/mu_zz, a_y = 1/mu_xx, e = eps (y plays the role of z).

Materials live on CELLS, arrays of shape (Nx, Ny). Unknowns live on NODES, shape (Nx+1, Ny+1);
node (i, j) sits at (i h, j h). Coefficients at interfaces are averaged so that the scheme comes
from integrating the equation over the dual cell of each node:
  - e at a node: mean of the 4 cells around it (u = E is tangential to every interface);
  - a_x on the link from node (i, j) to (i+1, j): mean of the 2 cells that share that link;
  - a_y on the link from node (i, j) to (i, j+1): likewise.

Perfect conductors: nodes with free = False are fixed to u = 0 (Dirichlet) and removed.
Open boundaries: stretched-coordinate PML, d/dy -> (1/s) d/dy with s = 1 + i sigma(rho) / k0 and
sigma = sigma_max (rho / L)^3, rho the depth into a layer of thickness L. With exp(-i omega t) a wave
exp(i k y) then decays as exp(-(k/k0) * integral of sigma), the same for every frequency.
Outside the layers s = 1. A waveguide mode decays with beta/k0 instead of 1, so near cutoff it is
damped less than a plane wave; the default strength 40 keeps the reflection below 0.01 % for the
modes used here (strength 12, as in the reference code, reflects about 2 % in the 34.85 mm feed at 5.5 GHz). The outer edge of the grid is a zero-flux (Neumann) boundary,
which the PML hides.
"""

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl


def _diff(n):
    """Forward difference without 1/h: (n links) x (n+1 nodes), row k gives u[k+1] - u[k]."""
    return sp.diags([-np.ones(n), np.ones(n)], [0, 1], shape=(n, n + 1))


def pml_profile(n, n_pml, strength, k0, h):
    """Stretch factors at the n+1 nodes and the n half-nodes (link centres) of one axis.

    strength = sigma_max * L, so a wave crossing the layer once (k = k0) is damped by exp(-strength / 4).
    """
    def s(pos):
        if n_pml == 0:
            return np.ones_like(pos, dtype=complex)
        depth = np.maximum(np.maximum(n_pml - pos, pos - ( n - n_pml )), 0) / n_pml   # rho / L, 0..1
        sigma_max = strength / ( n_pml * h )
        return 1 + 1j * sigma_max * depth**3 / k0
    return s(np.arange(n + 1.0)), s(np.arange(n) + 0.5)


def node_average(e_cell):
    """Mean of the 4 cells around each node; cells beyond the grid edge repeat the edge cells."""
    p = np.pad(e_cell, 1, mode="edge")
    return 0.25 * ( p[:-1, :-1] + p[1:, :-1] + p[:-1, 1:] + p[1:, 1:] )


def assemble(k0, h, e_cell, ax_cell, ay_cell, free=None, n_pml=(0, 0), pml_strength=40.0):
    """Sparse matrix of the operator on the free nodes, and the boolean mask of free nodes."""
    Nx, Ny = e_cell.shape
    if free is None:
        free = np.ones((Nx + 1, Ny + 1), bool)

    # coefficients on links: a_x on x-links (Nx, Ny+1), a_y on y-links (Nx+1, Ny)
    ax_link = 0.5 * np.pad(ax_cell, ((0, 0), (1, 1)), mode="edge")[:, :-1] \
        + 0.5 * np.pad(ax_cell, ((0, 0), (1, 1)), mode="edge")[:, 1:]
    ay_link = 0.5 * np.pad(ay_cell, ((1, 1), (0, 0)), mode="edge")[:-1, :] \
        + 0.5 * np.pad(ay_cell, ((1, 1), (0, 0)), mode="edge")[1:, :]

    sx_node, sx_half = pml_profile(Nx, n_pml[0], pml_strength, k0, h)
    sy_node, sy_half = pml_profile(Ny, n_pml[1], pml_strength, k0, h)

    # node index = i * (Ny+1) + j  (C order)
    Gx = sp.kron(_diff(Nx), sp.identity(Ny + 1)) / h       # nodes -> x-links
    Gy = sp.kron(sp.identity(Nx + 1), _diff(Ny)) / h       # nodes -> y-links
    Ax = sp.diags(( ax_link / sx_half[:, None] ).ravel())
    Ay = sp.diags(( ay_link / sy_half[None, :] ).ravel())
    Sx = sp.diags(np.repeat(1 / sx_node, Ny + 1))
    Sy = sp.diags(np.tile(1 / sy_node, Nx + 1))
    # d/dx(a_x du/dx) ~ -(1/s_x) Gx^T (a_x/s_x) Gx u: the transpose of a forward difference is minus a backward one
    L = -Sx @ Gx.T @ Ax @ Gx - Sy @ Gy.T @ Ay @ Gy + k0**2 * sp.diags(node_average(e_cell).ravel())
    keep = free.ravel()
    return L.tocsr()[keep][:, keep], free


def solve(k0, h, e_cell, ax_cell, ay_cell, source, free=None, n_pml=(0, 0), pml_strength=40.0):
    """Solve for u on the nodes (shape (Nx+1, Ny+1)); fixed nodes return 0."""
    A, free = assemble(k0, h, e_cell, ax_cell, ay_cell, free, n_pml, pml_strength)
    u = np.zeros(free.shape, complex)
    u[free] = spl.spsolve(A.tocsc(), -source[free])
    return u
