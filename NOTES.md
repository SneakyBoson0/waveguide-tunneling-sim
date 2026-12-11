# Notes per module

Three plain lines per module and one sentence for the talk. Draft; rewrite in your own words.

## config.py
Physical constants and the three parameter sets (ideal device, experimental device, lens).
Every script reads its parameters from here, so a number is changed in one place only.
The experimental device builds l2, l3, l4 from the number of cells m with the total length fixed at 60 mm.
Talk: "All parameters come from the two papers and live in a single file."

## materials.py
The split-ring permeability mu_xx(f) of Baena Eq. (9), negative between 5.35 and 5.90 GHz.
A lossy left-handed medium eps = mu = -1 + i delta.
With exp(-i omega t), losses are positive imaginary parts.
Talk: "The metamaterial is modelled by a resonant permeability that is negative in a 550 MHz band."

## layers.py
Each guide section carries one TE10 mode with E = A exp(-alpha s) + B exp(alpha s).
We sweep the ratio B/A from the output back to the input, then the forward amplitude from input to output; only decaying exponentials appear, so nothing overflows.
The same file gives the field profile and the slab transmission t(kx) used for the lens.
Talk: "A waveguide section in cutoff behaves like a slab for one evanescent plane wave, so one solver covers both papers."

## devices.py
Builds the list of sections for the ideal device (Fig. 2a, or 2b with l4 infinite) and for the measured device with m cells.
The measured device at each frequency gets mu_xx(f) in section 3.
In this 1D model the 34.85 mm to 24 mm width change only enters through the impedance of each section.
Talk: "The measured device is five sections: two feeds, two empty pieces in cutoff and the metamaterial."

## spectra.py
|S21| over frequency, peak finding with a parabola through three points, and the two matching frequencies.
Peaks are only searched in the mu < 0 band, and frequencies at f0 and f0 + df are nudged by 1 kHz.
Z2 = Z3 and sum(alpha l) = 0 only have solutions with alpha3 on the growing branch.
Talk: "The two conditions for perfect tunneling are met at 5.534 and 5.498 GHz, not at the same frequency, and that is why there are two peaks."

## fdfd2d.py
Solves d/dx(a_x du/dx) + d/dy(a_y du/dy) + k0^2 e u = -q on a square grid with sparse matrices.
Materials are on cells, the field on nodes; coefficients at interfaces are averaged, metal walls are nodes fixed to zero, and open ends are stretched-coordinate PMLs.
The same solver does the waveguide top view and the lens cross-section.
Talk: "The 2D solver makes no single-mode assumption, so it sees the real width steps."

## geometries.py and extraction.py
geometries builds the grid for the device (sections centred, walls follow the steps and sit on grid nodes); extraction launches a TE10 wave and projects the field on sin(pi x / a) at two monitors.
A second solve with the feed guide everywhere gives the incident wave, so S21 and S11 are ratios of projections.
Without steps the FDFD agrees with the cascade to 0.001, and |S11|^2 + |S21|^2 = 1 to 1e-6.
Talk: "We check the 2D solver against the 1D one where both must agree before trusting it where they differ."

## spectral.py
The image of a line source through a lossy slab, computed exactly as a sum over plane waves.
Each plane wave is multiplied by t_slab(kx); a change of variables (kx = k0 sin theta, k0 cosh psi) removes the 1/beta0 singularity so a plain trapezoid rule converges.
Also the FWHM of the image and the Marqués-Baena estimate 2 pi d / ln(2/delta).
Talk: "Losses cut off the evanescent waves the slab can rebuild, and the image width follows."
