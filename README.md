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

We derived the formulas used by the code. "Baena Eq. (n)" refers to paper 1 above, and "Marqués Eq. (n)" to paper 2.


### 0. Conventions

**Time dependence.** Every field is written as $\mathrm{Re}\{\mathbf{E}(\mathbf{r})\,e^{-i\omega t}\}$, the same choice as Baena. Following this convention:

- $\partial_t \to -i\omega$.
- A wave $e^{+i\beta y}$ with $\beta > 0$ travels towards $+y$, because the phase $\beta y - \omega t$
  is constant on $y = (\omega/\beta)\,t$. (See Baena Fig. (1))
- A passive (lossy) medium has $\mathrm{Im}\,\varepsilon > 0$ and $\mathrm{Im}\,\mu > 0$.

**Relative material parameters.** $\varepsilon$ and $\mu$ are always relative to vacuum, this means the absolute values are $\varepsilon_0\varepsilon$ and $\mu_0\mu$. The code stores only the relative numbers and multiplies by $\mu_0$ where needed (see `MU0` in `config.py`).

**Geometry of the guide.** The guide has width $a$ along $x$ (walls at $x = 0$ and $x = a$), the wave propagates along $y$, and the electric field points along $z$. The material may be anisotropic, with a diagonal permeability whose relevant components are $\mu_{xx}$ and $\mu_{yy}$.


Marqués uses $e^{+j\omega t}$. To translate any of their formulas, replace $j \to -i$.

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

For the simpler case of an empty guide ($\varepsilon = \mu_{xx} = \mu_{yy} = 1$):  $\alpha^2 = (\pi/a)^2 - k_0^2$.

- Below cutoff, $k_0 < \pi/a$: $\alpha$ is real and the mode is evanescent. $Z = -i\omega\mu_0/\alpha$
  is purely imaginary (inductive), so it carries no power on its own.
- Above cutoff: $\alpha = -i\beta$ with $\beta = \sqrt{k_0^2 - (\pi/a)^2}$, and $Z = \omega\mu_0/\beta$ is real.
  Since $\beta < k_0$, $Z = Z_0\,k_0/\beta$ is larger than the free-space impedance $Z_0 = \sqrt{\mu_0/\varepsilon_0}$.
- The cutoff is at $k_0 = \pi/a$, i.e. $f_c = c/(2a)$. For $a = 24$ mm this gives $f_c = 6.246$ GHz.

For an isotropic filling ($\mu_{xx} = \mu_{yy} = \mu$): 

$\alpha^2 = (\pi/a)^2 - k_0^2\varepsilon\mu$, so $f_c = c/(2a\sqrt{\varepsilon\mu})$. With $\varepsilon = 1.844$, $\mu = 1$, $a = 24$ mm this gives
4.599 GHz. Baena obtains $\varepsilon = 1.844$ from the measured cutoff (4.6 GHz) of the fully loaded guide.

Metamaterial with $\mu_{xx} < 0$, $\mu_{yy} = 1$ ("anticutoff"): 

$\alpha^2 = \mu_{xx}\left[(\pi/a)^2 - k_0^2\varepsilon\right]$. Above the ordinary cutoff the bracket is negative. Multiplied by $\mu_{xx} < 0$, $\alpha^2$ becomes positive, so the loaded guide is in cutoff *above* its cutoff frequency.

Sign of Z in the metamaterial:

Where such a medium is evanescent, the rule of Section 1.3 makes $\alpha$ real and positive, but $\mu_{xx} < 0$. So (1.5) gives the filled guide an impedance of the opposite sign to the empty guide's. The same happens for an ideal medium with $\varepsilon = \mu_{xx} = \mu_{yy} = -1$: $\alpha^2$ is the same as in the empty guide, but $Z$ flips
sign.

**Code**: `layers.Section`, `layers.te10_alpha_Z`, `layers.cutoff_frequency`.

**Tests** (`tests/test_layers.py`): cutoffs 6.246 and 4.599 GHz; real $\alpha > 0$ and imaginary $Z$ below cutoff; $\alpha = -i\beta$ and real $Z > Z_0$ above cutoff; decay in a lossy medium; and
`test_lhm_has_same_alpha_as_vacuum` (same $\alpha$, opposite $Z$ for $\varepsilon = \mu = -1$).


### 2. Cascade of sections: transmission and reflection

The device modelled is a chain of sections $1, 2, \dots, n$ along $y$. Each section is uniform with its own $a$, $\varepsilon$, $\mu_{xx}$, $\mu_{yy}$ and length $l_i$. Sections 1 and $n$ are semi-infinite feed guides. We keep only the TE10 mode (single-mode model).

#### 2.1 Field inside one section

Let $s$ be the distance from the left end of section $i$. The general solution is a forward and a backward wave. Using $E_z/H_x = +Z_i$ for the forward wave and $-Z_i$ for the backward wave (Section 1.2):

$$
\begin{aligned}
&E_z = A_i e^{-\alpha_i s} + B_i e^{+\alpha_i s},
\\
&H_x = \frac{A_i e^{-\alpha_i s} - B_i e^{+\alpha_i s}}{Z_i}.
\end{aligned}
\tag{2.1}
$$

The factor $\sin(\pi x/a)$ is common to all terms and drops out.

#### 2.2 One interface

Call $a, b$ the forward and backward amplitudes at the *right* end of section $i$, and $A, B$ the
amplitudes at the *left* end of section $j = i + 1$. At the interface $E_z$ and $H_x$ are tangential,
so both are continuous:

$$
\begin{aligned}
&a + b = A + B,
\\
&\frac{a - b}{Z_i} = \frac{A - B}{Z_j}.
\end{aligned}
$$

Write $r = Z_i/Z_j$ and multiply the second equation by $Z_i$: $a - b = r(A - B)$.
Adding and subtracting the two equations:

$$
\begin{aligned}
&a = \tfrac12\left[A(1+r) + B(1-r)\right],
\\
&b = \tfrac12\left[A(1-r) + B(1+r)\right].
\end{aligned}
\tag{2.2}
$$

In matrix form this is the interface matrix of the plan and of Baena Eq. (3):

$$
\begin{pmatrix} a \\ b \end{pmatrix}
= \frac12\begin{pmatrix} 1+r & 1-r \\ 1-r & 1+r \end{pmatrix}
\begin{pmatrix} A \\ B \end{pmatrix}.
$$

If $Z_i = Z_j$ then $r = 1$, the matrix is the identity, and the interface is invisible.

#### 2.3 Propagation along one section

Over the length $l_i$ the two waves change by $e^{\mp\alpha_i l_i}$:

$$
\begin{aligned}
&a = A_i e^{-\alpha_i l_i},
\\
&b = B_i e^{+\alpha_i l_i}.
\end{aligned}
\tag{2.3}
$$

#### 2.4 Boundary conditions at the ends

A unit wave comes in from the left, and nothing comes back from the right:

$$
\begin{aligned}
&(A_1, B_1) = (1, R),
\\
&(A_n, B_n) = (T, 0).
\end{aligned}
$$

Here $R$ and $T$ are the reflection and transmission coefficients of the $E$ field. In section 1 the
amplitudes are referred to its right end, the first interface. When the input and output guides are
equal, $|T|^2$ and $|R|^2$ are the power coefficients.

#### 2.5 Why we don't multiply transfer matrices

The textbook method starts from $(T, 0)$ and multiplies (2.2) and the inverse of (2.3) towards the input.
The inverse of (2.3) contains $e^{+\alpha_i l_i}$. In a long section in cutoff this number overflows.
For example, 2 m of empty guide at 5 GHz gives $e^{\alpha l} \approx 10^{68}$, and the energy terms
square it. The reference code has this problem.

#### 2.6 Stable method: carry the ratio Γ = B/A

This is the same idea as transforming a reflection coefficient along a transmission line.

**Step 1: the ratio across an interface.** Divide $b$ by $a$ in (2.2) and write $\Gamma_j = B/A$
in section $j$:

$$
\begin{aligned}
&\frac{b}{a} = \frac{(1-r) + (1+r)\,\Gamma_j}{(1+r) + (1-r)\,\Gamma_j},
\\
&\frac{A}{a} = \frac{2}{(1+r) + (1-r)\,\Gamma_j}.
\end{aligned}
\tag{2.4}
$$

**Step 2: the ratio along a section.** From (2.3),
$B_i/A_i = (b/a)\,e^{-2\alpha_i l_i}$. Since $\mathrm{Re}\,\alpha_i \ge 0$, we have
$|e^{-2\alpha_i l_i}| \le 1$, so this step never overflows.

**Step 3: right-to-left sweep.** Start with $\Gamma_n = 0$ in the output guide. Apply Step 1 at
each interface and Step 2 inside each finite section, moving left. At the first interface,
$b/a$ is $R$.

**Step 4: left-to-right sweep.** Start with the forward amplitude 1 at the first interface. At each
interface multiply by $A/a$ from (2.4). Inside each section multiply by $e^{-\alpha l}$. At the end
this gives $T = A_n$.

Only $e^{-\alpha l}$ appears, with modulus $\le 1$, so the method is stable for any length. Compared
with the reference code on 300 random devices, the largest relative difference was $2\times10^{-15}$.

Code: `layers._interface` (2.4), `layers.solve`, `layers.transmission`.
Tests: `test_long_section_does_not_overflow`, `test_energy_balance_lossless`
($|T|^2 + |R|^2 = 1$ without losses when input and output are equal).


### 3. Perfect tunneling

Consider five sections: input 1, empty section 2, filled section 3, empty section 4, output 5. Use the
matrix form of Section 2 (the stable sweep gives the same numbers).

**Step 1: matched impedances remove the inner interfaces.** If $Z_2 = Z_3 = Z_4$, the interface
matrices 2→3 and 3→4 are the identity (Section 2.2).

**Step 2: the three propagations combine.** What remains in the middle is a product of three
diagonal matrices, $\mathrm{diag}(e^{\alpha l}, e^{-\alpha l})$ for each section, which is

$$
\begin{aligned}
&\mathrm{diag}\!\left(e^{\Sigma}, e^{-\Sigma}\right),
\\
&\Sigma = \alpha_2 l_2 + \alpha_3 l_3 + \alpha_4 l_4 .
\end{aligned}
$$

**Step 3: zero total exponent.** If also $\Sigma = 0$, that product is the identity. Sections 2–4
disappear from the calculation.

**Step 4: the two outer interfaces cancel.** What remains is the interface 1→2 followed by the
interface 4→5. With $Z_4 = Z_2$ and $Z_5 = Z_1$ the second one has $r' = Z_2/Z_1 = 1/r$, and
its matrix is the inverse of the first one. You can check this by multiplying the two $2\times2$
matrices of (2.2). So the whole product is the identity, which gives $T = 1$ and $R = 0$.

The conditions

$$
\boxed{\;Z_2 = Z_3 = Z_4, \qquad \alpha_2 l_2 + \alpha_3 l_3 + \alpha_4 l_4 = 0\;}
\tag{3.1}
$$

are Baena Eq. (6).

**Step 5: the ideal left-handed section.** Let section 3 have $\varepsilon_3 = \mu_3 = -1$ and the same
width as sections 2 and 4. Then (1.4) gives $\alpha_3^2 = (-1)\left[(\pi/a)^2/(-1) - k_0^2(-1)\right] = \alpha_2^2$.
With the default root of Section 1.3, $Z_3 = -Z_2$ (Section 1.4), so the
matching needs the other root, $\alpha_3 = -\alpha_2$. Then (1.5) gives

$$
Z_3 = -\frac{i\omega\mu_0(-1)}{-\alpha_2} = -\frac{i\omega\mu_0}{\alpha_2} = Z_2 .
$$

The second condition becomes $\alpha_2(l_2 - l_3 + l_4) = 0$, that is $l_3 = l_2 + l_4$.

The field decays along $l_2$, *grows* by exactly the same factor along $l_3$,
and decays again along $l_4$. The evanescent wave is amplified, not created: the left-handed
section restores the amplitude that the empty sections lost.

With $\varepsilon_3 = \mu_3 = -1 + i\delta$ the cancellation is no longer exact. For the
ideal device of Baena Fig. 2a ($a = 24$ mm, $l_2 = l_4 = 15$ mm, $l_3 = 30$ mm, feed $\varepsilon = 2$,
5 GHz), $|T| = 0.861$ for $\delta = 0.01$ and $0.287$ for $\delta = 0.1$. With section 3 empty
instead, $|T| = 0.0179$.

**Code**: the device of Baena Fig. 2a is `devices.ideal_device`.

**Tests**: `test_perfect_tunneling` ($|T| = 1$, $|R| < 10^{-9}$), `test_losses`, `test_empty_section_3`.


### 4. Permeability of the split-ring medium

The metamaterial section of the experimental device (Section 5) is filled with split-ring resonators. Baena models their
permeability along $x$ with a lossless resonance (Baena Eq. (9)):

$$
\begin{aligned}
&\mu_{xx}(f) = \frac{\mu_{xx}^{\text{abs}}}{\mu_0} = 1 + \frac{\delta f\,(2 f_0 + \delta f)}{f_0^2 - f^2},
\\ \\
&f_0 = 5.35\ \text{GHz},\quad \delta f = 0.55\ \text{GHz}.
\end{aligned}
$$

This is a Lorentz model. The resonator has a restoring force, so the response diverges at the
resonance $f_0$. A Drude model has no restoring force and no resonance.
The other component is $\mu_{yy} = 1$.

**Step 1: where $\mu_{xx}$ diverges.** The denominator vanishes at $f = f_0$, so $\mu_{xx} \to \pm\infty$
there. Just above $f_0$ the denominator is small and negative, so $\mu_{xx} \to -\infty$.

**Step 2: where $\mu_{xx}$ crosses zero.** Set $\mu_{xx} = 0$:

$$
f_0^2 - f^2 = -\delta f\,(2 f_0 + \delta f)
\;\Longrightarrow\;
f^2 = f_0^2 + 2 f_0\,\delta f + \delta f^2 = (f_0 + \delta f)^2 ,
$$

so the zero is at $f_0 + \delta f = 5.90$ GHz. This is why the formula is written with
$\delta f(2f_0 + \delta f)$: $\delta f$ is exactly the width of the negative band.

**Step 3: the negative band.** Between $f_0$ and $f_0 + \delta f$ the fraction is negative and
larger than 1 in magnitude, so $\mu_{xx} < 0$. Outside that band $\mu_{xx} > 0$.

**Step 4: optional losses.** The paper is lossless. The code allows a damping $\gamma$ (in Hz):

$$
\mu_{xx} = 1 + \frac{\delta f\,(2f_0+\delta f)}{f_0^2 - f^2 - i\gamma f}.
$$

To check the sign, multiply the fraction above and below by the complex conjugate of the denominator:

$$
\frac{1}{(f_0^2 - f^2) - i\gamma f} = \frac{(f_0^2 - f^2) + i\gamma f}{(f_0^2 - f^2)^2 + \gamma^2 f^2}.
$$

The numerator $\delta f(2f_0+\delta f)$ is positive, so $\mathrm{Im}\,\mu_{xx} > 0$ at every frequency.
That is the correct sign for a lossy medium under $e^{-i\omega t}$ (Section 0).

**Step 5: the ideal lossy left-handed medium.** For the ideal device and the lens we use
$\varepsilon = \mu = -1 + i\delta$ with $\delta \ge 0$, again with positive imaginary part.

Between 5.35 and 5.90 GHz the filled guide is in its anticutoff regime (Section 1.4), and the empty 24 mm guide is also in cutoff (below 6.25 GHz). So an empty section and a filled one are both evanescent at the same frequency, which is the situation of Section 3.

**Code**: `materials.mu_xx_lorentz`, `materials.lossy_lhm`.

*Tests*: `tests/test_materials.py` (negative only between 5.35 and 5.90 GHz, zero at 5.90 GHz,
$\mathrm{Im}\,\mu > 0$ with damping).


### 5. The experimental device and the double peak

**Geometry.** Feed guides 34.85 mm wide (WR-137, empty, cutoff $c/2a$ = 4.301 GHz; the drawing says 35 mm),
a central guide $a = 24$ mm wide and 60 mm long, and $m$ unit cells of $d = 6$ mm:

$$
\begin{aligned}
&l_3 = m\,d,
\\
&l_2 = l_4 = \frac{60\ \text{mm} - l_3}{2}.
\end{aligned}
$$

For $m = 3$: $l_3 = 18$ mm and $l_2 = l_4 = 21$ mm. Device section 3 has $\varepsilon = 1.844$, $\mu_{yy} = 1$
and $\mu_{xx}(f)$ from Section 4.

**Step 1: the two conditions now depend on frequency.** Sections 2 and 4 are identical, so
$Z_2 = Z_4$ holds automatically. The remaining conditions of (3.1), $Z_2 = Z_3$ and $\Sigma = 0$,
are each met at one frequency inside the negative-$\mu$ band, but not at the same one. For $m = 3$:

- $Z_2 = Z_3$ at 5.534 GHz,
- $\Sigma = 0$ at 5.498 GHz.

**Step 2: two frequencies give two peaks.** Because the two conditions are not met at the same
frequency, $|T| = 1$ is reached at two nearby frequencies rather than one. With the cascade they are
5.520 and 5.593 GHz.

**Step 3: the peaks merge.** As $l_3$ grows, the two frequencies approach each other and the peaks merge. With the paper's parameters this happens between $l_3 = 3.3d$ and $3.4d$. For $m = 4$ and $m = 5$ there is only one peak, below 1 (0.79 at 5.554 GHz and 0.36 at 5.577 GHz).

**Code**: `devices.experiment_device`, `spectra.s21`, `spectra.refined_peaks`, `spectra.matching_conditions`.

**Tests**: `test_double_peak_m3`, `tests/test_spectra.py`.


### 6. Field profiles

Once `solve` has given $A_i$ and $B_i$ in every section, the field on the axis follows from (2.1).

**Step 1: a common coordinate.** Put $y = 0$ at the first interface (start of section 2), and let the finite sections occupy consecutive intervals $[y_{i-1}, y_i)$. In section $i$, $s = y - y_{i-1}$.

**Step 2: avoid the growing exponential.** Writing $B_i e^{+\alpha_i s}$ directly would again evaluate $e^{+\alpha l}$. Instead use the backward amplitude at the right end, $b_i = B_i e^{\alpha_i l_i}$ (which `solve` already gives as $\Gamma_{\text{right}}\,a_i$), and write

$$
E_z(s) = A_i e^{-\alpha_i s} + b_i\,e^{-\alpha_i (l_i - s)}, \qquad 0 \le s \le l_i .
$$

Both exponents have $\mathrm{Re} \le 0$ over the whole section.

**Step 3: input and output guides.** For $y < 0$, $E_z = e^{-\alpha_1 y} + R\,e^{+\alpha_1 y}$. In the output guide there is only the forward wave, $T e^{-\alpha_n (y - y_{\text{end}})}$.

**Step 4: what the profiles show.**

- Fig. 2b of Baena (section 4 infinitely long): $|E|$ decays along $l_2$, grows along $l_3$ and is back to its initial value at $y = 2l_3$.
- Why an evanescent section must hold both exponentials. In section 2 below cutoff, $\alpha$ is real and $Z_2 = -iX$ is purely imaginary. The time-averaged power flux is $P = \tfrac12\mathrm{Re}\{E_z H_x^*\}$. Using (2.1), the $|A|^2$ and $|B|^2$ terms are real and get divided by the imaginary $Z_2^*$, so they drop out of the real part. Only the cross term survives:

$$
P = \frac{\mathrm{Im}\{B\,A^*\}}{X}.
$$

  A pure decaying wave ($B = 0$) carries no power. Power gets through a section in cutoff only if both the decaying and the growing parts are present. Their sum is what makes the profile in Fig. 2a more complicated than "decay–growth–decay". With the $\varepsilon = 2$ feed, $|E|$ actually goes growth–decay–growth–decay. This is still to be compared with Baena Fig. 2a.

**Code**: `layers.field_profile`.

**Tests**: continuity of $E$ at every interface, symmetric $|E|$ for perfect tunneling, $|E(2l_3)|/|E(0)| = 1$ for Fig. 2b.


### 7. Transmission through a slab for one spatial frequency

This section is the bridge to the lens. A line source radiates a spectrum of plane waves $e^{ik_x x}$. We need the transmission of one of them through a slab $0 < z < d$ of material $(\varepsilon, \mu)$, with vacuum on both sides.

#### 7.1 Setup (TE: E along the line source)

Let $E = E_y(z)\,e^{ik_x x}$ point along the source. The wave equation (1.3) with an isotropic medium gives $\partial_z^2 E_y + \beta^2 E_y = 0$, with

$$
\begin{aligned}
&\beta_0 = \sqrt{k_0^2 - k_x^2}\ \ (\text{vacuum, } \mathrm{Im}\,\beta_0 \ge 0),
\\
&\beta = \sqrt{k_0^2\varepsilon\mu - k_x^2}\ \ (\text{slab}).
\end{aligned}
$$

For $|k_x| > k_0$, $\beta_0$ is imaginary and the wave is evanescent. These are the waves that carry the sub-wavelength detail.

**Boundary conditions.** Tangential $E$ is continuous. Tangential $H$ is $H_x \propto (1/\mu)\,\partial_z E_y$ by Faraday's law, as in (1.1). So the two continuous quantities are

$$
E_y \quad\text{and}\quad \Psi = \frac{1}{\mu}\partial_z E_y .
$$

#### 7.2 Derivation

**Step 1: fields at the two faces.** On the left, $E = e^{i\beta_0 z} + r\,e^{-i\beta_0 z}$, so at $z = 0$: $E(0) = 1 + r$ and $\Psi(0) = i\beta_0(1 - r)$ (vacuum, $\mu = 1$). On the right, $E = t\,e^{i\beta_0 (z-d)}$, so at $z = d$: $E(d) = t$ and $\Psi(d) = i\beta_0 t$.

**Step 2: propagate through the slab.** Inside the slab $E(z) = E(0)\cos\beta z + \dfrac{E'(0)}{\beta}\sin\beta z$, with $E'(0) = \mu\Psi(0)$. So

$$
\begin{aligned}
&E(d) = E(0)\cos\beta d + \frac{\mu\Psi(0)}{\beta}\sin\beta d,
\\
&\Psi(d) = -\frac{\beta}{\mu}E(0)\sin\beta d + \Psi(0)\cos\beta d .
\end{aligned}
$$

**Step 3: substitute.** Define $p = \beta/(\mu\beta_0)$, and write $u = 1 + r$, $v = 1 - r$ (so $u + v = 2$). Dividing the second equation by $i\beta_0$:

$$
\begin{aligned}
&t = u\cos\beta d + \frac{i}{p}\,v\sin\beta d,
\\
&t = i p\,u\sin\beta d + v\cos\beta d .
\end{aligned}
$$

**Step 4: solve.** Subtracting the two equations gives $u(\cos\beta d - ip\sin\beta d) = v(\cos\beta d - \tfrac{i}{p}\sin\beta d)$. Together with $u + v = 2$,

$$
\begin{aligned}
&u = \frac{2(\cos\beta d - \tfrac{i}{p}\sin\beta d)}{D},
\\
&v = \frac{2(\cos\beta d - ip\sin\beta d)}{D},
\\
&D = 2\cos\beta d - i\left(p + \tfrac1p\right)\sin\beta d .
\end{aligned}
$$

Put these in the first equation for $t$. The $\sin\cos$ terms cancel and $\cos^2 + \sin^2 = 1$ remains:

$$
\begin{aligned}
&\boxed{\;t_{\text{slab}} = \frac{1}{\cos\beta d - \tfrac{i}{2}\left(p + \tfrac1p\right)\sin\beta d}\;},
\\
&p = \frac{\beta}{\mu\,\beta_0}\ \ (\text{TE}).
\end{aligned}
\tag{7.1}
$$

**TM (H along the source).** Repeat the same steps with $H$ in place of $E$. The continuous quantities become $H$ and $(1/\varepsilon)\partial_z H$, so $p = \beta/(\varepsilon\beta_0)$. This is the case of Marqués Eq. (6).

**The root of β does not matter.** Changing $\beta \to -\beta$ flips $p$ and $\sin\beta d$ together, so (7.1) is unchanged.

#### 7.3 Checks

- **Vacuum slab** ($\varepsilon = \mu = 1$): $p = 1$, so $t = 1/(\cos\beta_0 d - i\sin\beta_0 d) = e^{i\beta_0 d}$. That is free propagation over $d$.
- **Perfect lens** ($\varepsilon = \mu = -1$): $\beta^2 = \beta_0^2$. Take $\beta = \beta_0$; then $p = -1$, $p + 1/p = -2$, and

  $$t = \frac{1}{\cos\beta_0 d + i\sin\beta_0 d} = e^{-i\beta_0 d}.$$

  The slab *undoes* a propagation of length $d$ for every $k_x$, including the evanescent ones, where $e^{-i\beta_0 d}$ is growing. With the source at $z = 0$, the slab between $d/2$ and $3d/2$, and the image at $z = 2d$, the total factor is $e^{i\beta_0 d/2}\,e^{-i\beta_0 d}\,e^{i\beta_0 d/2} = 1$. This is the same amplification of evanescent waves as in Section 3.
- **Link with the waveguide.** The TE10 mode $\sin(\pi x/a)$ is the sum of two plane waves with $k_x = \pm\pi/a$. For an isotropic medium, $\alpha^2$ in (1.4) is $(\pi/a)^2 - k_0^2\varepsilon\mu = -\beta^2$ with $k_x = \pi/a$, so $\alpha = -i\beta$. The guide is one spatial frequency of the slab problem.

#### 7.4 Resolution limit with losses (Marqués Eq. (10))

Let $\varepsilon = \mu = -1 + i\delta$ and take $k_x \gg k_0$, so $\beta \approx \beta_0 \approx i\kappa$ with $\kappa \approx k_x$.

**Step 1.** $p \approx 1/\mu$, so

$$
p + \frac1p \approx \frac1\mu + \mu = \frac{1 + \mu^2}{\mu}
= \frac{2 - 2i\delta - \delta^2}{-1 + i\delta} \approx -2 + \delta^2 .
$$

**Step 2.** Use $\cos(i\kappa d) = \cosh\kappa d$ and $\sin(i\kappa d) = i\sinh\kappa d$. The denominator of (7.1) becomes

$$
\cosh\kappa d + \tfrac12(-2 + \delta^2)\sinh\kappa d
= e^{-\kappa d} + \frac{\delta^2}{4}\left(e^{\kappa d} - e^{-\kappa d}\right).
$$

**Step 3.** The first term gives the perfect image ($t \approx e^{\kappa d}$). It dominates while $e^{-\kappa d} > \tfrac{\delta^2}{4}e^{\kappa d}$, i.e. $e^{2\kappa d} < 4/\delta^2$:

$$
\begin{aligned}
&k_{t,\max}\,d \approx \ln\frac{2}{\delta},
\\
&\Delta l \sim \frac{2\pi}{k_{t,\max}} = \frac{2\pi d}{\ln(2/\delta)} .
\end{aligned}
$$

The resolution improves only logarithmically as the losses go down. The deviation from the ideal transfer function is measured by $F(k_t) = |t_{\text{slab}}\,e^{i\beta_0 d} - 1|$ (Marqués Eq. (11)).

**Code**: `layers.t_slab`.

**Tests**: vacuum slab gives free propagation; perfect lens $t\,e^{i\beta_0 d} = 1$ up to $k_x = 5k_0$; the $k_t$ where $F = 0.5$ is within 6 % of $\ln(2/\delta)/d$ for $\delta = 10^{-2}$ and $10^{-3}$.


## Numerical methods

The physics above is solved with three independent methods. Each one is checked against another one, or against an exact result, before it is used for a figure.

| Method | Used for | Code |
|---|---|---|
| Layered (single-mode) solver | Waveguide spectra and field profiles, slab transfer function | `layers.py`, `spectra.py` |
| Spectral reconstruction | Exact field of the lens | `spectral.py` |
| 2D finite differences (FDFD) | Waveguide with the real width steps, lens without approximations | `fdfd2d.py`, `geometries.py`, `extraction.py` |


### M1. Layered solver in practice

The algorithm is derived in Sections 2 and 6. Here are three practical points.

**Sampling near the resonance.** Without damping, $\mu_{xx}$ is infinite at $f_0$ and zero at $f_0 + \delta f$. At the zero, $\alpha_3 = Z_3 = 0$ and the interface formula divides by zero. A round frequency grid hits both values exactly, so any frequency within 1 kHz of them is moved up by 1 kHz.

**Peak positions.** The two peaks of the measured device are only about 73 MHz apart. Instead of a very fine grid, each local maximum $s_1$ (with neighbours $s_0$, $s_2$ on a grid of step $\Delta f$) is refined with the parabola through the three points. Write the parabola as $s(u) = s_1 + bu + cu^2$, with $u$ in grid steps. Fitting $u = -1, 0, 1$ gives $b = (s_2 - s_0)/2$ and $c = (s_0 - 2s_1 + s_2)/2$. The vertex is at

$$
\begin{aligned}
&u^* = -\frac{b}{2c} = \frac{1}{2}\,\frac{s_0 - s_2}{s_0 - 2 s_1 + s_2},
\\
&f_\text{peak} = f_1 + u^*\Delta f,
\\
&s_\text{peak} = s_1 - \tfrac14 (s_0 - s_2)\,u^* .
\end{aligned}
$$

**Matching frequencies.** The two conditions of Baena Eq. (6) are found separately with a root finder (Brent's method). With the default root of Section 1.3 they read $Z_2 + Z_3 = 0$ and $\alpha_2(l_2 + l_4) - \alpha_3 l_3 = 0$, because the growing root flips the signs of $\alpha_3$ and $Z_3$. In cutoff both impedances are imaginary, so only the imaginary part of $Z_2 + Z_3$ is solved for.

**Code**: `spectra.s21`, `spectra.refined_peaks`, `spectra.matching_conditions`.


### M2. Spectral reconstruction of the lens field

**Step 1: the source as a sum of plane waves.** A unit line source along $y$ at the origin solves $\nabla^2 u + k_0^2 u = -\delta(x)\delta(z)$. Under $e^{-i\omega t}$ the outgoing solution is $u = \tfrac{i}{4}H_0^{(1)}(k_0\rho)$. To expand it in plane waves, Fourier transform in $x$: $u = \frac{1}{2\pi}\int \tilde u(k_x, z)\,e^{ik_x x}\,dk_x$. Then $\partial_z^2\tilde u + \beta_0^2\tilde u = -\delta(z)$, with $\beta_0 = \sqrt{k_0^2 - k_x^2}$. The outgoing solution is $\tilde u = C e^{i\beta_0 |z|}$ with $\mathrm{Im}\,\beta_0 \ge 0$ (decaying for $|k_x| > k_0$). Integrate the equation across $z = 0$: the derivative must jump by $-1$. It goes from $-i\beta_0 C$ just below to $+i\beta_0 C$ just above, a jump of $2i\beta_0 C$. So $2i\beta_0 C = -1$, i.e. $C = i/(2\beta_0)$:

$$
\tilde u(k_x, z) = \frac{i}{2\beta_0}\,e^{i\beta_0 |z|}.
$$

**Step 2: the slab replaces a vacuum thickness d.** In vacuum, a plane wave travelling from $z = 0$ to $z$ picks up $e^{i\beta_0 z}$. With the slab between $d/2$ and $3d/2$ it travels $z - d$ in vacuum and crosses the slab with $t_\text{slab}$ (Section 7). Multiple reflections between source and slab are neglected, as in Marqués. Behind the slab:

$$
\tilde E(k_x, z) = \frac{i}{2\beta_0}\,t_\text{slab}(k_x)\,e^{i\beta_0 (z - d)} .
$$

**Step 3: use the symmetry.** The integrand is even in $k_x$, so $e^{ik_x x} \to \cos(k_x x)$ and the integral over the whole line is twice the integral over $k_x > 0$:

$$
E(x, z) = \frac{1}{\pi}\int_0^\infty \tilde E(k_x, z)\cos(k_x x)\,dk_x .
$$

**Step 4: remove the singularity at $k_x = k_0$.** The factor $1/\beta_0$ is infinite there. Change variables:

- propagating part, $k_x = k_0\sin\theta$ with $0 \le \theta \le \pi/2$: $\beta_0 = k_0\cos\theta$ and $dk_x = k_0\cos\theta\,d\theta$, so $dk_x/\beta_0 = d\theta$;
- evanescent part, $k_x = k_0\cosh\psi$ with $\psi \ge 0$: $\beta_0 = ik_0\sinh\psi$ and $dk_x = k_0\sinh\psi\,d\psi$, so $dk_x/\beta_0 = -i\,d\psi$.

Both integrands are now smooth, and the trapezoidal rule converges quickly. At $k_x = k_0$ exactly, $p$ is infinite and $t_\text{slab} \to 0$, which the code sets by hand.

**Step 5: where to stop.** The evanescent integral is cut at $k_x = 150\,k_0$, far beyond the resolution limit $k_{t,\max} \approx \ln(2/\delta)/d$ of Section 7.4. Beyond that, $t_\text{slab}$ no longer amplifies and the factor $e^{i\beta_0(z-d)}$ kills the integrand.

**Step 6: image width.** The width of the image is the full width at half maximum (FWHM) of $|E|^2$ on the image plane $z = 2d$, found by linear interpolation where the normalized intensity crosses 0.5. The estimate $2\pi d/\ln(2/\delta)$ of Marqués Eq. (10) is a length scale, not a FWHM, so the two are compared in trend, not in value.

Units: lengths in wavelengths ($\lambda = 1$, $k_0 = 2\pi$).

**Code**: `spectral.field`, `spectral.image`, `spectral.fwhm`.


### M3. Two-dimensional finite differences (FDFD)

#### M3.1 One equation for both problems

Both the waveguide (seen from the top) and the lens cross section obey

$$
\partial_x\!\left(a_x\,\partial_x u\right) + \partial_y\!\left(a_y\,\partial_y u\right) + k_0^2\,e\,u = -q .
\tag{M.1}
$$

- Waveguide: $u = E_z$, $a_x = 1/\mu_{yy}$, $a_y = 1/\mu_{xx}$, $e = \varepsilon$. This is Eq. (1.3) with a source.
- Lens: $u = E_y$ (along the line source), $a_x = 1/\mu_{zz}$, $a_y = 1/\mu_{xx}$, $e = \varepsilon$, and the second coordinate plays the role of $z$.

#### M3.2 Grid

The grid is uniform with step $h$. Materials live on **cells**, an array of shape $(N_x, N_y)$. Unknowns live on **nodes**, an array of shape $(N_x + 1, N_y + 1)$, with node $(i, j)$ at $(ih, jh)$. So every material interface runs along grid lines, and nodes sit on the interfaces.

#### M3.3 Discretization by integrating over the dual cell

**Step 1: the dual cell.** Around node $(i, j)$ take the square $[x_{i-1/2}, x_{i+1/2}] \times [y_{j-1/2}, y_{j+1/2}]$ of side $h$. It overlaps the four cells that touch the node, a quarter of each.

**Step 2: integrate the x term.** By the fundamental theorem of calculus,

$$
\iint \partial_x(a_x\,\partial_x u)\,dx\,dy = \int_{y_{j-1/2}}^{y_{j+1/2}} \Big[a_x\,\partial_x u\Big]_{x_{i-1/2}}^{x_{i+1/2}} dy .
$$

On the right face $x = x_{i+1/2}$, $\partial_x u \approx (u_{i+1,j} - u_{i,j})/h$. That face crosses two cells, half its length in each, so $\int a_x\,dy = h \cdot \tfrac12(a_x^{\text{cell}\,1} + a_x^{\text{cell}\,2})$. Therefore **$a_x$ on an x-link is the mean of the two cells that share that link**. The same holds for $a_y$ on a y-link.

Physically, $a_x\partial_x u$ is proportional to $H_y$ (Eq. 1.1), which is tangential, and so continuous, across interfaces normal to $y$. Along the face it sees the two cells side by side, like two parallel conductances, which gives the arithmetic mean.

**Step 3: integrate the mass term.** $u = E$ is tangential to every interface, so it is continuous and nearly constant over the dual cell. Then $\iint k_0^2 e\,u \approx k_0^2 u_{i,j}\iint e = k_0^2 u_{i,j}\,h^2\,\bar e$, where **$\bar e$ is the mean of the four surrounding cells**.

**Step 4: the five-point stencil.** Dividing everything by $h^2$:

$$
\frac{a_{x,i+\frac12}(u_{i+1,j} - u_{i,j}) - a_{x,i-\frac12}(u_{i,j} - u_{i-1,j})}{h^2} +
\frac{a_{y,j+\frac12}(u_{i,j+1} - u_{i,j}) - a_{y,j-\frac12}(u_{i,j} - u_{i,j-1})}{h^2} +
k_0^2\,\bar e_{i,j}\,u_{i,j} = -q_{i,j} .
$$

Each row of the matrix has five non-zero entries.

**Step 5: matrix form.** With $G_x$ the forward-difference matrix from nodes to x-links (divided by $h$), $\partial_x(a_x\partial_x u) \approx -G_x^{\mathsf T} A_x G_x u$. The transpose of a forward difference is minus a backward difference, which gives the minus sign. In the code:

$$
\begin{aligned}
&L = -S_x G_x^{\mathsf T} \frac{A_x}{s_x} G_x - S_y G_y^{\mathsf T}\frac{A_y}{s_y} G_y + k_0^2\,\mathrm{diag}(\bar e),
\\
&L u = -q ,
\end{aligned}
$$

where the $s$ factors come from the PML (M3.5) and are 1 outside it. The sparse system is solved with a direct solver (`scipy.sparse.linalg.spsolve`).

#### M3.4 Metal walls (PEC)

On a perfect conductor the tangential $E$ vanishes, so $u = 0$ on and outside the metal (Dirichlet condition). Those nodes are simply removed from the system.

At a width step the wall changes position from one cell column to the next. A node is kept only if it lies **strictly inside** the guide in **both** cell columns next to it. This puts the metal faces of the steps (the short walls normal to $y$) on the right nodes, too.

**Walls on nodes.** Every wall must fall on a node, so on a uniform grid every width is a whole number of cells. For the values of $h$ we use the 24 mm guide is exact, but the 34.85 mm feed is rounded to the nearest multiple of $h$: 34.75 mm for $h = 0.25$ mm, and 34.8 mm for $h = 0.4$, 0.2 and 0.1 mm. The error is at most $h/2$ and disappears as $h \to 0$. In the single-mode model, a feed 0.1 mm narrower moves the peaks by about 0.3 MHz.

#### M3.5 Open ends: perfectly matched layer (PML)

**Step 1: stretched coordinates.** Inside a layer of thickness $L$ at the end of the grid, replace $\partial_y \to \frac{1}{s(y)}\partial_y$ with

$$
\begin{aligned}
&s = 1 + \frac{i\,\sigma(\rho)}{k_0},
\\
&\sigma = \sigma_\text{max}\left(\frac{\rho}{L}\right)^3 ,
\end{aligned}
$$

where $\rho$ is the depth into the layer. Equation (M.1) becomes $\frac{1}{s}\partial_y\!\left(\frac{a_y}{s}\partial_y u\right)$, which is why $s$ appears at nodes ($S$) and at link centres ($A/s$) in the matrix.

**Step 2: why it absorbs.** A wave $e^{iky}$ becomes $e^{ik\int s\,dy}$. Since $ik\int s\,dy = iky - \frac{k}{k_0}\int\sigma\,dy$, its amplitude drops by

$$
\exp\!\left(-\frac{k}{k_0}\int_0^L \sigma\,d\rho\right) = \exp\!\left(-\frac{k}{k_0}\,\frac{\sigma_\text{max} L}{4}\right).
$$

The code calls $\sigma_\text{max}L$ the strength, so a plane wave ($k = k_0$) crossing the layer once is damped by $e^{-\text{strength}/4}$. For a plane wave this is independent of frequency. Inside the layer the impedance is unchanged, so in the continuum there is no reflection at its entrance. On the grid the cubic profile keeps that reflection small.

**Step 3: waveguide modes need a stronger layer.** For the TE10 mode, $k = \beta$, and near cutoff $\beta/k_0$ is small, so the mode is damped less than a plane wave. The reference code uses strength 12, which reflects about 2 % of the mode in the feed at 5.5 GHz. We use 40 (below 0.01 %) and check that 80 gives the same peaks.

**Step 4: keep left-handed media out of the layer.** A standard PML does not absorb correctly in a medium with $\varepsilon, \mu < 0$. If the slab reaches the layer, the solution can be dominated by fields at the boundary. The lens slab therefore ends at least $0.3\lambda$ before the PML.

The outer edge of the grid is a zero-flux (Neumann) boundary, hidden behind the PML.

#### M3.6 Sources

A discrete delta function is $1/h$ per dimension.

- **Waveguide:** a source row $q = \sin(\pi x/a)\,\delta(y - y_s)$ in the input feed launches the TE10 mode, so $q_{i,j_s} = \sin(\pi x_i/a)/h$.
- **Lens:** a point source $q = \delta(x)\delta(z)$ at the centre node, $q = 1/h^2$. In vacuum the solution is $\tfrac{i}{4}H_0^{(1)}(k_0\rho)$, the same normalization as in M2, so the two methods can be compared directly.

#### M3.7 From the field to $S_{21}$ and $S_{11}$

**Step 1: project on the mode.** In a guide of width $a$ any field is $E_z = \sum_n c_n(y)\sin(n\pi x/a)$. The modes are orthogonal, $\int_0^a \sin(n\pi x/a)\sin(m\pi x/a)\,dx = \tfrac a2\delta_{nm}$, so

$$
c_1(y) = \frac{2}{a}\int_0^a E_z(x, y)\sin\frac{\pi x}{a}\,dx .
$$

The projection removes the higher-order modes excited at the steps. They are in cutoff anyway, and the monitors are placed far from the steps.

**Step 2: normalize with a reference run.** Solve twice: the device, and a straight guide filled with the input feed everywhere. In the reference, the monitors see only the incident wave. Then

$$
\begin{aligned}
&S_{21} = \frac{c_1^\text{device}(y_\text{out})}{c_1^\text{ref}(y_\text{out})},
\\
&S_{11} = \frac{c_1^\text{device}(y_\text{in}) - c_1^\text{ref}(y_\text{in})}{c_1^\text{ref}(y_\text{in})} .
\end{aligned}
$$

This cancels the source normalization and the propagation phase in the feeds.

**Code**: `fdfd2d.assemble`, `fdfd2d.solve`; `geometries.waveguide`, `geometries.material_maps`, `extraction.s_parameters`; `geometries.lens`, `extraction.lens_field`.


### M4. How the methods check each other

- Layered solver: perfect tunneling, energy balance $|T|^2 + |R|^2 = 1$, independence from the root of $\alpha$, and agreement with the reference code to $2\times10^{-15}$.
- FDFD: the attenuation and phase of a mode in a uniform guide match $\alpha$ and $\beta$ from Eq. (1.4). Without width steps the problem is separable, so FDFD must reproduce the cascade. In vacuum it must reproduce the Green's function.
- Spectral method against FDFD for the lens.
- Grid convergence: the FDFD peaks and dip of the measured device are computed at $h$ = 0.4, 0.2 and 0.1 mm (all three build the feed as 34.8 mm, so only $h$ changes). Each halving of $h$ shrinks the change by about 3.5, as expected for a second-order scheme.
