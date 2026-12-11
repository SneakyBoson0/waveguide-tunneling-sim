"""F2: m = 3 spectrum, single-mode cascade against 2D FDFD with the real 34.85 mm -> 24 mm width steps.

This is the project's new result: the paper models the steps only through impedances.
Writes figures/f2_cascade_vs_fdfd.pdf and results/f2_cascade_vs_fdfd.json (about 4 minutes).
Run from the repository root:  python analysis/f2_cascade_vs_fdfd.py
"""

import matplotlib.pyplot as plt
import numpy as np

from wgsim import devices, extraction, geometries, plotting, results, spectra

H = 0.2e-3          # feed rounds to 34.8 mm (see geometries.py), same as in the convergence study


def main():
    plotting.use_style()
    band = spectra.negative_mu_band()
    fs_fine = np.linspace(5.45e9, 5.65e9, 8001)
    s_cas = spectra.s21(fs_fine, 3)
    f_cas, _ = spectra.refined_peaks(fs_fine, s_cas, *band, threshold=0.5)
    k_dip = ( fs_fine > f_cas[0] ) & ( fs_fine < f_cas[1] )

    G = geometries.waveguide(devices.experiment_device_2d(), H)
    s21 = lambda f: abs( extraction.s_parameters(G, f)[1] )
    fs = np.linspace(5.45e9, 5.65e9, 41)
    s_fd = np.array([s21(f) for f in fs])

    # refine the two peaks and the dip between them with a bounded search around the sweep's estimates
    f_pk, _ = spectra.refined_peaks(fs, s_fd, *band, threshold=0.5)
    peaks = [spectra.refine_extremum(s21, f, 6e6) for f in f_pk]
    dip = spectra.refine_extremum(s21, 0.5 * ( peaks[0][0] + peaks[1][0] ), 15e6, kind="min")

    fig, ax = plt.subplots()
    ax.plot(fs_fine / 1e9, s_cas, color=plotting.RAMP[0], label="cascade (impedance steps)")
    ax.plot(fs / 1e9, s_fd, "o-", color=plotting.ACCENT, ms=3.5, lw=1.4, label=f"2D FDFD, real width steps (h = {H*1e3:g} mm)")
    ax.set_xlabel("frequency (GHz)")
    ax.set_ylabel(r"$|S_{21}|$")
    ax.set_ylim(0, 1.05)
    ax.legend(loc="lower center")
    path = plotting.save(fig, "f2_cascade_vs_fdfd")

    results.save("f2_cascade_vs_fdfd", {
        "h_mm": H * 1e3,
        "cascade_peaks_GHz": f_cas / 1e9,
        "cascade_min_between_peaks": s_cas[k_dip].min(),
        "fdfd_peaks_GHz": [p[0] / 1e9 for p in peaks],
        "fdfd_peak_values": [p[1] for p in peaks],
        "fdfd_min_between_peaks": dip[1],
        "fdfd_f_min_GHz": dip[0] / 1e9,
    })
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
