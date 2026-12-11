"""F2b: 2D field |E_z(x, y)| of the m = 3 device with the real 34.85 mm -> 24 mm width steps, at the
first FDFD transmission peak.

The map shows what the single-mode cascade leaves out: near the metal faces of the steps the field is
not a pure TE10 profile, because the steps excite higher-order modes (TE30, TE50, ...) that are in
cutoff and decay within a few mm. The TE10 projection at the monitors removes them from S21.
Same grid as F2 (h = 0.2 mm, feed built as 34.8 mm, see geometries.py).
Writes figures/f2b_field_map.pdf and results/f2b_field_map.json (about 1 minute).
Run from the repository root:  python analysis/f2b_field_map.py
"""

import matplotlib.pyplot as plt
import numpy as np

from wgsim import devices, extraction, geometries, plotting, results, spectra
from wgsim.config import EXPERIMENT as p

H = 0.2e-3          # same grid as F2
F_GUESS = 5.512e9   # first FDFD peak of F2, refined again below
L_FEED, L_PML = 60e-3, 30e-3   # geometries.waveguide defaults, written out to locate the device [ m ]
Y_VIEW = (-25e-3, 85e-3)       # shown range, measured from the first width step [ m ]


def main():
    plotting.use_style()
    G = geometries.waveguide(devices.experiment_device_2d(), H, L_feed=L_FEED, L_pml=L_PML)
    s21 = lambda f: abs( extraction.s_parameters(G, f)[1] )
    f_pk, _ = spectra.refine_extremum(s21, F_GUESS, 3e6)
    (S11, S21), u = extraction.s_parameters(G, f_pk, return_field=True)

    # node coordinates: x centred on the guide axis, y = 0 at the first width step
    _, _, _, free = geometries.material_maps(G, f_pk)
    x = G.x_nodes - G.W / 2
    y = np.arange(u.shape[1]) * G.h - ( L_PML + L_FEED )
    l2, l3, l4 = p.lengths(3)
    view = ( y >= Y_VIEW[0] ) & ( y <= Y_VIEW[1] )

    E = np.abs( u[:, view] )
    E = E / E.max()
    E = np.where(free[:, view], E, np.nan)          # metal (fixed nodes) drawn in grey

    cmap = plt.get_cmap("Blues").copy()
    cmap.set_bad("#d9d9d9")
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    im = ax.pcolormesh(y[view] * 1e3, x * 1e3, E, cmap=cmap, vmin=0, vmax=1, shading="auto", rasterized=True)
    for yy in (l2, l2 + l3):
        ax.axvline(yy * 1e3, color=plotting.REFERENCE, ls="--", lw=0.8)
    ax.text(-12, 0.42 * G.widths[0] * 1e3, "WR-137", ha="center", fontsize=8, color=plotting.REFERENCE)
    ax.text(( l2 + l3 / 2 ) * 1e3, 0.42 * G.widths[0] * 1e3, "MTM", ha="center", fontsize=8, color=plotting.REFERENCE)
    ax.text(( l2 + l3 + l4 ) * 1e3 + 12, 0.42 * G.widths[0] * 1e3, "WR-137", ha="center", fontsize=8,
            color=plotting.REFERENCE)
    ax.set_aspect("equal")
    ax.grid(False)
    ax.set_xlabel("y (mm)")
    ax.set_ylabel("x (mm)")
    ax.set_title(rf"$|E_z(x, y)|$ at the first peak, {f_pk / 1e9:.4f} GHz (h = {H * 1e3:g} mm)", loc="left", fontsize=9)
    fig.colorbar(im, ax=ax, label=r"$|E_z|$ / max", shrink=0.7, pad=0.02)
    path = plotting.save(fig, "f2b_field_map")

    results.save("f2b_field_map", {
        "h_mm": H * 1e3,
        "feed_width_built_mm": round( G.widths[0] * 1e3, 6 ),
        "f_peak_GHz": f_pk / 1e9,
        "abs_S21": abs( S21 ),
        "abs_S11": abs( S11 ),
    })
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
