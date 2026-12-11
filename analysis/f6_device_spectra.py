"""F6: transmission spectra of the experimental device for m = 3, 4, 5 and 10 cells (Baena et al., Figs. 8 and 9).

Single-mode cascade, lossless Lorentz mu_xx. Writes figures/f6_device_spectra.pdf and
results/f6_device_spectra.json. Run from the repository root.
"""

import matplotlib.pyplot as plt
import numpy as np

from wgsim import layers, plotting, results, spectra
from wgsim.config import EXPERIMENT as p

MS = (3, 4, 5, 10)


def main():
    plotting.use_style()
    fs = np.linspace(4.8e9, 6.4e9, 32001)          # 50 kHz steps
    band = spectra.negative_mu_band()
    f_empty = layers.cutoff_frequency(p.a)
    f_filled = layers.cutoff_frequency(p.a, p.eps_mtm)
    out = {"empty_guide_cutoff_GHz": f_empty / 1e9, "filled_guide_cutoff_GHz": f_filled / 1e9,
           "mu_negative_band_GHz": [band[0] / 1e9, band[1] / 1e9], "per_m": {}}

    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.axvspan(band[0] / 1e9, band[1] / 1e9, color=plotting.MTM_FILL, lw=0, zorder=0)
    ax.text(5.625, -78, r"$\mu_{xx} < 0$", ha="center", color=plotting.REFERENCE)
    ax.axvline(f_empty / 1e9, color=plotting.REFERENCE, ls=":", lw=0.8)
    ax.text(f_empty / 1e9 - 0.02, -78, "empty-guide\ncutoff", ha="right", color=plotting.REFERENCE, fontsize=8)
    for m, color in zip(MS, plotting.RAMP):
        s = spectra.s21(fs, m)
        ax.plot(fs / 1e9, 20 * np.log10( np.maximum(s, 1e-12) ), color=color, lw=1.4, label=f"m = {m}")
        f_pk, s_pk = spectra.refined_peaks(fs, s, *band)
        in_band = ( fs > band[0] ) & ( fs < band[1] )
        k = np.argmax(s[in_band])
        out["per_m"][str(m)] = {"peaks_in_band_GHz": f_pk / 1e9, "peak_values": s_pk,
                                "max_in_band": s[in_band][k], "f_max_GHz": fs[in_band][k] / 1e9}
    ax.set_xlim(4.8, 6.4)
    ax.set_ylim(-80, 3)
    ax.set_xlabel("frequency (GHz)")
    ax.set_ylabel(r"$|S_{21}|$ (dB)")
    ax.legend(loc="lower left")

    path = plotting.save(fig, "f6_device_spectra")
    results.save("f6_device_spectra", out)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
