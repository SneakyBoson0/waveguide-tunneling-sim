# waveguide-tunneling-sim

Electrodinámica II (UNAL, 2026-2). 
Simulation of evanescent-wave amplification by left-handed media in a waveguide below cutoff and in a slab lens, replicating results of the respective papers

1. J. D. Baena, L. Jelinek, R. Marqués, and F. Medina, "Near-perfect tunneling and amplification of evanescent electromagnetic waves in a waveguide filled by a metamaterial: Theory and experiments," Phys. Rev. B 72, 075116 (2005). doi:10.1103/PhysRevB.72.075116
2. R. Marqués and J. D. Baena, "Effect of losses and dispersion on the focusing properties of left-handed media," Microw. Opt. Technol. Lett. 41, 290–294 (2004). doi:10.1002/mop.20117

## Setup

    python -m venv .venv
    .venv\Scripts\activate        (Windows)   or   source .venv/bin/activate
    pip install -r requirements.txt
    pip install -e .
    python -m pytest -q

## Documentation

- [Physics background](docs/physics.md): conventions, the TE10 mode in an anisotropic guide, the cascade of sections, perfect tunneling, the split-ring permeability, the double peak, field profiles and the slab transfer function (sections 0–7).
- [Numerical methods](docs/numerical-methods.md): the layered solver in practice, the spectral reconstruction of the lens field, 2D finite differences (FDFD), and how the methods check each other (M1–M4).
