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


## Physics background

We derived the formulas used by the code. "Baena Eq. (n)" refers to paper 1 above.


### 0. Conventions

**Time dependence.** Every field is written as $\mathrm{Re}\{\mathbf{E}(\mathbf{r})\,e^{-i\omega t}\}$, the same choice as Baena. Following this convention:

- $\partial_t \to -i\omega$.
- A wave $e^{+i\beta y}$ with $\beta > 0$ travels towards $+y$, because the phase $\beta y - \omega t$
  is constant on $y = (\omega/\beta)\,t$. (See Baena Fig. (1))
- A passive (lossy) medium has $\mathrm{Im}\,\varepsilon > 0$ and $\mathrm{Im}\,\mu > 0$.

**Relative material parameters.** $\varepsilon$ and $\mu$ are always relative to vacuum, this means the absolute values are $\varepsilon_0\varepsilon$ and $\mu_0\mu$. The code stores only the relative numbers and multiplies by $\mu_0$ where needed (see `MU0` in `config.py`).

**Geometry of the guide.** The guide has width $a$ along $x$ (walls at $x = 0$ and $x = a$), the wave propagates along $y$, and the electric field points along $z$. The material may be anisotropic, with a diagonal permeability whose relevant components are $\mu_{xx}$ and $\mu_{yy}$.


### 1. The TE10 mode in a guide filled with an anisotropic medium

#### 1.1 Maxwell's equations for a field along z

Without sources, and with $\partial_t \to -i\omega$, Faraday's and Ampère's laws read

$$
\begin{aligned}
&\nabla \times \mathbf{E} = i\omega\mu_0\,\overline{\overline{\mu}}\,\mathbf{H},
\\ 
&\nabla \times \mathbf{H} = -i\omega\varepsilon_0\varepsilon\,\mathbf{E}.
\end{aligned}
$$

Take $\mathbf{E} = E_z(x,y)\,\hat{\mathbf{z}}$, independent of $z$. Its curl is

$$
\nabla\times\mathbf{E} = \hat{\mathbf{x}}\,\partial_y E_z - \hat{\mathbf{y}}\,\partial_x E_z .
$$

Because $\overline{\overline{\mu}}$ is diagonal,

$$
\begin{aligned}
i\omega\mu_0\mu_{xx} H_x = \partial_y E_z,
\\
i\omega\mu_0\mu_{yy} H_y = -\partial_x E_z .
\end{aligned}
\tag{1.1}
$$

So $\mathbf{H}$ lies in the $xy$ plane. The field is "TE" with respect to $z$, $E$ is perpendicular to the plane in which it varies.

Now, on Ampere's law, only the $z$ component of $\nabla\times\mathbf{H}$ is non-zero:

$$
\partial_x H_y - \partial_y H_x = -i\omega\varepsilon_0\varepsilon\,E_z .
\tag{1.2}
$$

Solve (1.1) for $H_x$ and $H_y$ and put them in (1.2):

$$
\frac{1}{i\omega\mu_0}\left[-\partial_x\!\left(\frac{1}{\mu_{yy}}\partial_x E_z\right)
-\partial_y\!\left(\frac{1}{\mu_{xx}}\partial_y E_z\right)\right] = -i\omega\varepsilon_0\varepsilon E_z .
$$

Multiply both sides by $-i\omega\mu_0$ and use $k_0^2 = \omega^2\mu_0\varepsilon_0$, since $-i \cdot i = 1$ and $-i\omega\mu_0 \cdot (-i\omega\varepsilon_0) = -\omega^2\mu_0\varepsilon_0$:

$$
\partial_x\!\left(\frac{1}{\mu_{yy}}\partial_x E_z\right)
+\partial_y\!\left(\frac{1}{\mu_{xx}}\partial_y E_z\right)
+k_0^2\,\varepsilon\,E_z = 0 .
\tag{1.3}
$$

This is the scalar wave equation for an anisotropic medium. Inside one section the material is
uniform, so the $1/\mu$ factors come out of the derivatives.

#### 1.2 The mode

Let's start with the boundary conditions. The walls at $x = 0$ and $x = a$ are perfect conductors. Because $E_z$ is tangential to them, we have $E_z = 0$ there.

Using separation of variables, the lowest mode that vanishes at both walls is

$$
E_z(x,y) = E_0 \sin\!\left(\frac{\pi x}{a}\right) e^{-\alpha y}.
$$

Baena writes $\cos(\pi x/a)$ with walls at $x = \pm a/2$. It is the same mode with the origin shifted.

Now, onto the dispersion relation. The derivatives are $\partial_x^2 E_z = -(\pi/a)^2 E_z$ and $\partial_y^2 E_z = \alpha^2 E_z$. Putting them in (1.3) and dividing by $E_z$:

$$
-\frac{(\pi/a)^2}{\mu_{yy}} + \frac{\alpha^2}{\mu_{xx}} + k_0^2\varepsilon = 0
\quad\Longrightarrow\quad
\boxed{\;\alpha^2 = \mu_{xx}\left[\frac{(\pi/a)^2}{\mu_{yy}} - k_0^2\,\varepsilon\right]\;}
\tag{1.4}
$$

This is the first equation of Baena Eq. (8).

For the impedance, define the wave impedance of the forward wave as $Z = E_z/H_x$. From (1.1), with $E_z \propto e^{-\alpha y}$ we have $\partial_y E_z = -\alpha E_z$, so

$$
H_x = \frac{-\alpha E_z}{i\omega\mu_0\mu_{xx}}
\quad\Longrightarrow\quad
\boxed{\;Z = \frac{E_z}{H_x} = -\frac{i\omega\mu_0\mu_{xx}}{\alpha}\;}
\tag{1.5}
$$

This is the second equation of Baena Eq. (8). For the backward wave $e^{+\alpha y}$ the same steps give $E_z/H_x = -Z$. This sign matters as soon as a section holds both waves.

#### 1.3 Choosing the root of α

Equation (1.4) gives $\alpha^2$, so there are two roots, $\pm\alpha$. We pick one following:

- **Evanescent or lossy:** take $\mathrm{Re}\,\alpha > 0$. Then $e^{-\alpha y}$ decays towards $+y$.
- **Propagating and lossless** ($\alpha^2 < 0$, so $\alpha$ is purely imaginary): take
  $\alpha = -i\beta$ with $\beta > 0$. Then $e^{-\alpha y} = e^{+i\beta y}$ is a wave travelling
  towards $+y$ (Section 0).

In a section of finite length the field is in general a sum of both exponentials, $A e^{-\alpha y} + B e^{+\alpha y}$. Swapping $\alpha \to -\alpha$ only swaps the roles of $A$ and $B$, and by (1.5) it also flips the sign of $Z$. As long as $\alpha$ and $Z$ come from the same root, the field is the same. The rule above is only a convention that identifies $e^{-\alpha y}$ with the wave going right.

#### 1.4 Special cases

For the simpler case of an empty guide ($\varepsilon = \mu_{xx} = \mu_{yy} = 1$): $\alpha^2 = (\pi/a)^2 - k_0^2$.

- Below cutoff, $k_0 < \pi/a$: $\alpha$ is real and the mode is evanescent. $Z = -i\omega\mu_0/\alpha$
  is purely imaginary (inductive), so it carries no power on its own.
- Above cutoff: $\alpha = -i\beta$ with $\beta = \sqrt{k_0^2 - (\pi/a)^2}$, and $Z = \omega\mu_0/\beta$ is real.
  Since $\beta < k_0$, $Z = Z_0\,k_0/\beta$ is larger than the free-space impedance $Z_0 = \sqrt{\mu_0/\varepsilon_0}$.
- The cutoff is at $k_0 = \pi/a$, i.e. $f_c = c/(2a)$. For $a = 24$ mm this gives $f_c = 6.246$ GHz.

For an isotropic filling ($\mu_{xx} = \mu_{yy} = \mu$): $\alpha^2 = (\pi/a)^2 - k_0^2\varepsilon\mu$, so $f_c = c/(2a\sqrt{\varepsilon\mu})$. With $\varepsilon = 1.844$, $\mu = 1$, $a = 24$ mm this gives
4.599 GHz. Baena obtains $\varepsilon = 1.844$ from the measured cutoff (4.6 GHz) of the fully loaded guide.

**Metamaterial with $\mu_{xx} < 0$, $\mu_{yy} = 1$** ("anticutoff"):
$\alpha^2 = \mu_{xx}\left[(\pi/a)^2 - k_0^2\varepsilon\right]$. Above the ordinary cutoff the bracket is negative. Multiplied by $\mu_{xx} < 0$, $\alpha^2$ becomes positive, so the loaded guide is in cutoff *above* its cutoff frequency.

**Sign of Z in the metamaterial.** Where such a medium is evanescent, the rule of Section 1.3 makes $\alpha$ real and positive, but
$\mu_{xx} < 0$. So (1.5) gives the filled guide an impedance of the opposite sign to the empty guide's. The same happens for an ideal
medium with $\varepsilon = \mu_{xx} = \mu_{yy} = -1$: $\alpha^2$ is the same as in the empty guide, but $Z$ flips
sign.

Code: `layers.Section`, `layers.te10_alpha_Z`, `layers.cutoff_frequency`.
Tests (`tests/test_layers.py`): cutoffs 6.246 and 4.599 GHz; real $\alpha > 0$ and imaginary $Z$ below cutoff; $\alpha = -i\beta$ and real $Z > Z_0$ above cutoff; decay in a lossy medium; and
`test_lhm_has_same_alpha_as_vacuum` (same $\alpha$, opposite $Z$ for $\varepsilon = \mu = -1$).


