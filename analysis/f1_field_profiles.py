"""F1: field profiles of the ideal device (Baena et al., Figs. 2 and 3).

(a) |E(y)| for section 3 with eps = mu = -1 + i*delta, delta = 0, 0.01, 0.1, and with section 3 empty.
(b) Section 4 extended to infinity: the field at y = 2 l3 equals the field at y = 0.
Writes figures/f1_field_profiles.pdf and results/f1_field_profiles.json.
Run from the repository root:  python analysis/f1_field_profiles.py
"""

import matplotlib.pyplot as plt
import numpy as np

from wgsim import layers, plotting, results
from wgsim import materials as M
from wgsim.config import IDEAL as p
from wgsim.layers import Section


def device(m3, l4=p.l4):
    out = [Section(p.a, eps=p.eps_feed), Section(p.a, p.l2), Section(p.a, p.l3, m3, m3, m3)]
    if l4 is None:                       # semi-infinite empty section 4
        return out + [Section(p.a)]
    return out + [Section(p.a, l4), Section(p.a, eps=p.eps_feed)]


def main():
    plotting.use_style()
    y = np.linspace(-10e-3, 70e-3, 2001)
    cases = [("lossless", -1.0), (r"$\delta = 0.01$", M.lossy_lhm(0.01)), (r"$\delta = 0.1$", M.lossy_lhm(0.1))]
    out = {}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 3.4), sharey=True)
    for ax in (ax1, ax2):
        ax.axvspan(p.l2 * 1e3, ( p.l2 + p.l3 ) * 1e3, color=plotting.MTM_FILL, zorder=0, lw=0)
        ax.set_xlabel("y (mm)")
    for (label, m3), color in zip(cases, plotting.RAMP):
        ax1.plot(y * 1e3, np.abs( layers.field_profile(p.f, device(m3), y) ), color=color, label=label)
        out[label.strip("$").replace(r"\delta = ", "delta=")] = abs( layers.transmission(p.f, device(m3))[0] )
    ax1.plot(y * 1e3, np.abs( layers.field_profile(p.f, device(1.0), y) ), color=plotting.REFERENCE,
             ls="--", label="section 3 empty")
    out["empty"] = abs( layers.transmission(p.f, device(1.0))[0] )
    ax1.set_ylabel(r"$|E_z|$ / incident amplitude")
    ax1.set_title("(a) finite device", loc="left")
    ax1.legend()

    E_inf = layers.field_profile(p.f, device(-1.0, l4=None), y)
    ax2.plot(y * 1e3, np.abs( E_inf ), color=plotting.RAMP[0], label="lossless")
    ax2.axvline(2 * p.l3 * 1e3, color=plotting.REFERENCE, lw=0.8, ls=":")
    ax2.set_title(r"(b) $l_4 \to \infty$", loc="left")
    ratio = abs( layers.field_profile(p.f, device(-1.0, l4=None), [2 * p.l3])[0] ) / \
        abs( layers.field_profile(p.f, device(-1.0, l4=None), [0.0])[0] )

    path = plotting.save(fig, "f1_field_profiles")
    results.save("f1_field_profiles", {"f_Hz": p.f, "abs_T": out, "E(2 l3)/E(0), l4 infinite": ratio})
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
