"""F3 and F4: the slab lens, d = 0.3 wavelengths (Marqués and Baena).

F3: |E| map from the FDFD solver for delta = 0.01, with the slab outlined.
F4: (a) image-plane intensity for delta = 0.1, 0.01, 0.001 (spectral lines, FDFD dots) and in vacuum;
    (b) FWHM against delta: spectral, FDFD and the estimate 2 pi d / ln(2/delta) (a length scale, not a FWHM).
Writes figures/f3_lens_field.pdf, figures/f4_lens_resolution.pdf, results/f3_f4_lens.json (about 1 minute).
Run from the repository root:  python analysis/f3_f4_lens.py
"""

import matplotlib.pyplot as plt
import numpy as np

from wgsim import extraction, geometries, plotting, results, spectral
from wgsim.config import LENS

D = LENS.d
DELTAS = (0.1, 0.01, 0.001)
DELTAS_CURVE = np.logspace(-4, -0.5, 15)


def image_plane(G, u):
    c = G.coords
    i0, k = np.argmin(np.abs( c )), np.argmin(np.abs( c - 2 * D ))
    return c[i0:], u[i0:, k]


def main():
    plotting.use_style()
    x = np.linspace(0, 0.7, 141)
    out = {"d_lambda": D, "fwhm": {}, "fwhm_curve": {}}

    # F3: field map
    G = geometries.lens(D, 0.01)
    u = extraction.lens_field(G)
    c = G.coords
    view = np.abs( c ) <= 1.0
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    im = ax.pcolormesh(c[view], c[view], np.abs( u[np.ix_(view, view)] ).T, cmap="Blues",
                       vmax=np.percentile(np.abs( u[np.ix_(view, view)] ), 99), shading="auto", rasterized=True)
    ax.add_patch(plt.Rectangle((-1.0, D / 2), 2.0, D, fill=False, ec=plotting.ACCENT, lw=1.2))
    ax.axhline(2 * D, color=plotting.REFERENCE, ls=":", lw=0.8)
    ax.text(0.97, 2 * D + 0.03, "image plane", ha="right", color=plotting.REFERENCE, fontsize=8)
    ax.set_aspect("equal")
    ax.grid(False)
    ax.set_xlabel(r"x ($\lambda$)")
    ax.set_ylabel(r"z ($\lambda$)")
    fig.colorbar(im, ax=ax, label=r"$|E|$ (arb. units)", shrink=0.85)
    plotting.save(fig, "f3_lens_field")

    # F4 (a): image profiles
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.6))
    vac = np.abs( spectral.field(x, 2 * D, D, 1, 1, slab=False) ) ** 2
    ax1.plot(x, vac / vac.max(), color=plotting.REFERENCE, ls="--", label="no slab")
    for delta, color in zip(DELTAS, plotting.RAMP):
        I = np.abs( spectral.image(x, D, delta) ) ** 2
        G = geometries.lens(D, delta)
        xf, uf = image_plane(G, extraction.lens_field(G))
        If = np.abs( uf ) ** 2
        ax1.plot(x, I / I.max(), color=color, label=rf"$\delta = {delta:g}$")
        sel = xf <= 0.7
        ax1.plot(xf[sel][::4], ( If / If.max() )[sel][::4], "o", color=color, ms=3)
        out["fwhm"][f"delta={delta:g}"] = {"spectral": spectral.fwhm(x, I), "fdfd": spectral.fwhm(xf, If),
                                           "estimate": spectral.resolution_estimate(D, delta)}
    ax1.set_xlabel(r"x ($\lambda$)")
    ax1.set_ylabel(r"$|E|^2$ on the image plane (normalized)")
    ax1.set_title("(a) image profiles (lines spectral, dots FDFD)", loc="left", fontsize=9)
    ax1.legend(fontsize=8)

    # F4 (b): FWHM against delta
    w = [spectral.fwhm(x, np.abs( spectral.image(x, D, dl) ) ** 2) for dl in DELTAS_CURVE]
    out["fwhm_curve"] = {"delta": DELTAS_CURVE, "spectral": w,
                         "estimate": [spectral.resolution_estimate(D, dl) for dl in DELTAS_CURVE]}
    ax2.semilogx(DELTAS_CURVE, w, color=plotting.RAMP[0], label="spectral")
    ax2.semilogx(DELTAS, [out["fwhm"][f"delta={dl:g}"]["fdfd"] for dl in DELTAS], "o", color=plotting.ACCENT, label="FDFD")
    ax2.semilogx(DELTAS_CURVE, out["fwhm_curve"]["estimate"], color=plotting.REFERENCE, ls="--",
                 label=r"$2\pi d / \ln(2/\delta)$")
    ax2.set_xlabel(r"loss $\delta$")
    ax2.set_ylabel(r"width ($\lambda$)")
    ax2.set_title("(b) image width", loc="left", fontsize=9)
    ax2.legend(fontsize=8)
    plotting.save(fig, "f4_lens_resolution")

    print(f"wrote {results.save('f3_f4_lens', out)}")


if __name__ == "__main__":
    main()
