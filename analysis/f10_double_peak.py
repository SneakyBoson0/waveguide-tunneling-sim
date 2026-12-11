"""Baena et al. Figs. 10 and 11: the double tunneling peak of the m = 3 device.

(a) |S21| near the peaks for l3 = 3.0d to 3.6d with the total length fixed at 60 mm: the two peaks
    approach and merge. The frequencies where Z2 = Z3 and where sum(alpha*l) = 0 are marked for l3 = 3d.
(b) |E(y)| along the device at the two peak frequencies of l3 = 3d.
Writes figures/f10_double_peak.pdf and results/f10_double_peak.json. Run from the repository root.
"""

import matplotlib.pyplot as plt
import numpy as np

from wgsim import layers, plotting, results, spectra
from wgsim.config import EXPERIMENT as p
from wgsim.devices import experiment_device

L3_OVER_D = (3.0, 3.2, 3.3, 3.4, 3.6)


def main():
    plotting.use_style()
    band = spectra.negative_mu_band()
    fs = np.linspace(5.45e9, 5.65e9, 8001)          # 25 kHz steps
    out = {"double_peak_vs_l3": {}}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.6))
    ramp = ["#0e3d7e", "#1757ac", "#2370cd", "#519ced", "#84b9f3"]   # five steps of the same blue ramp
    for m, color in zip(L3_OVER_D, ramp):
        s = spectra.s21(fs, m)
        f_pk, s_pk = spectra.refined_peaks(fs, s, *band, threshold=0.5)
        out["double_peak_vs_l3"][f"l3={m}d"] = {"peaks_GHz": f_pk / 1e9, "peak_values": s_pk}
        ax1.plot(fs / 1e9, s, color=color, lw=1.4, label=f"$l_3 = {m}d$")
    f_Z, f_sum = spectra.matching_conditions(3)
    out["l3=3d: Z2=Z3 at GHz"] = f_Z / 1e9
    out["l3=3d: sum alpha l = 0 at GHz"] = f_sum / 1e9
    for f, lab in ((f_Z, "$Z_2 = Z_3$"), (f_sum, r"$\Sigma\alpha_i l_i = 0$")):
        ax1.axvline(f / 1e9, color=plotting.REFERENCE, ls=":", lw=0.8)
        ax1.text(f / 1e9, 0.03, lab, rotation=90, ha="right", va="bottom", color=plotting.REFERENCE, fontsize=8)
    ax1.set_xlabel("frequency (GHz)")
    ax1.set_ylabel(r"$|S_{21}|$")
    ax1.set_ylim(0, 1.05)
    ax1.set_title("(a) peaks merge as $l_3$ grows", loc="left")
    ax1.legend(loc="lower right", fontsize=8)

    l2, l3, l4 = p.lengths(3)
    y = np.linspace(-10e-3, 70e-3, 1601)
    ax2.axvspan(l2 * 1e3, ( l2 + l3 ) * 1e3, color=plotting.MTM_FILL, lw=0, zorder=0)
    f_pk = out["double_peak_vs_l3"]["l3=3.0d"]["peaks_GHz"]
    for f, color in zip(f_pk, (plotting.RAMP[0], plotting.RAMP[2])):
        E = layers.field_profile(f * 1e9, experiment_device(f * 1e9, 3), y)
        ax2.plot(y * 1e3, np.abs( E ), color=color, label=f"{f:.3f} GHz")
    ax2.set_xlabel("y (mm)")
    ax2.set_ylabel(r"$|E_z|$ / incident amplitude")
    ax2.set_title("(b) field at the two peaks, $l_3 = 3d$", loc="left")
    ax2.legend()

    path = plotting.save(fig, "f10_double_peak")
    results.save("f10_double_peak", out)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
