# Assumptions of the Models

- Time dependence exp(-i omega t), so losses appear as positive imaginary parts of eps and mu. Same convention as Baena et al.; Marqués uses exp(+j omega t) (accordingly we replace j -> -i).
- Feed guides of the experimental device although labeled as 35 mm wide in the drawing its also said to follow the WR-137 standard, so we take the actual value of 34.85 mm. 
- Single-mode (cascade) model of the measured device: the width step from 34.85 mm to 24 mm only changes the TE10 impedance; higher-order modes at the step are ignored. Baena et al. use the same model; the 2D FDFD (M3) removes this assumption.
- Lossless Lorentz mu_xx (no damping) for the device spectra, as in the paper's theory curves.
