"""F8 (table): grid convergence of the FDFD result with width steps, m = 3.

For h = 0.4, 0.2 and 0.1 mm (all three build the feed as 34.8 mm, see geometries.py): the two peak frequencies and the minimum of |S21| between them.
Each feature is located with 5 solves around a starting guess and a parabola through them (the
features move by less than 1 MHz between grids, so one set of guesses is enough).
Also a PML check at h = 0.4 mm with strength 12 (the reference code's value) and 80.
Writes results/f8_fdfd_convergence.json (about 10 minutes, mostly h = 0.1 mm).
Run from the repository root:  python analysis/f8_fdfd_convergence.py
"""

import time

import numpy as np

from wgsim import devices, extraction, fdfd2d, geometries, results

GUESS = {"peak_1": (5.5121e9, 1e6), "dip": (5.5449e9, 3e6), "peak_2": (5.5976e9, 1e6)}   # (centre, step)


def parabola_vertex(fun, centre, step):
    f = centre + step * np.arange(-2, 3)
    s = np.array([fun(x) for x in f])
    c2, c1, c0 = np.polyfit(( f - centre ) / step, s, 2)
    t = -c1 / ( 2 * c2 )
    if abs( t ) > 2:
        raise RuntimeError(f"extremum outside the sampled window around {centre/1e9:.4f} GHz")
    return centre + t * step, c0 + c1 * t + c2 * t**2


def features(h, pml_strength=40.0):
    G = geometries.waveguide(devices.experiment_device_2d(), h)
    solve = fdfd2d.solve
    fdfd2d.solve = lambda *a, **k: solve(*a, **{**k, "pml_strength": pml_strength})
    try:
        s21 = lambda f: abs( extraction.s_parameters(G, f)[1] )
        out = {name: parabola_vertex(s21, *g) for name, g in GUESS.items()}
    finally:
        fdfd2d.solve = solve
    return {"peaks_GHz": [out["peak_1"][0] / 1e9, out["peak_2"][0] / 1e9],
            "peak_values": [out["peak_1"][1], out["peak_2"][1]],
            "min_between_peaks": out["dip"][1], "f_min_GHz": out["dip"][0] / 1e9}


def main():
    out = {"grid": {}, "pml_check_h=0.4mm": {}}
    for h in (0.4e-3, 0.2e-3, 0.1e-3):
        t = time.time()
        out["grid"][f"h={h*1e3:g}mm"] = {**features(h), "seconds": round(time.time() - t, 1)}
        print(f"h = {h*1e3:g} mm:", out["grid"][f"h={h*1e3:g}mm"], flush=True)
    for strength in (12.0, 80.0):
        out["pml_check_h=0.4mm"][f"strength={strength:g}"] = features(0.4e-3, strength)
    print(f"wrote {results.save('f8_fdfd_convergence', out)}")


if __name__ == "__main__":
    main()
