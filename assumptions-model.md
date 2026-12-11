# Assumptions of the Models

- Time dependence exp(-i omega t), so losses appear as positive imaginary parts of eps and mu. Same convention as Baena et al.; Marqués uses exp(+j omega t) (accordingly we replace j -> -i).
- Feed guides of the experimental device although labeled as 35 mm wide in the drawing its also said to follow the WR-137 standard, so we take the actual value of 34.85 mm. 
- Single-mode (cascade) model of the measured device: the width step from 34.85 mm to 24 mm only changes the TE10 impedance; higher-order modes at the step are ignored. Baena et al. use the same model; the 2D FDFD (M3) removes this assumption.
- Lossless Lorentz mu_xx (no damping) for the device spectra, as in the paper's theory curves.
- 2D H-plane model: the height step between the commercial feed and the central guide is not modelled; the metamaterial is a homogeneous anisotropic medium. Project plan, pitfall 8.
- PML strength 40 (sigma_max * L) for every FDFD run. The reference code's 12 lets a near-cutoff TE10 mode reflect about 2 %, which moves the FDFD peaks by 1-2 MHz and the dip by 0.01 (checked against strength 80 in the convergence study).
- FDFD feed width: walls must sit on grid nodes, so the 34.85 mm feed is built as 34.8 mm (h = 0.4, 0.2, 0.1 mm). In the single-mode model this shifts the peaks by about 0.15 MHz.
- Lens: TE polarization (E along the line source) in the FDFD; with eps = mu the TE and TM images are identical (tested). Slab 2.4 wavelengths wide, ending 0.3 wavelengths before the PML. Project plan, pitfall 1.
