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
