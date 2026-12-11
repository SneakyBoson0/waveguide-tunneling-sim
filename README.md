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
are each met at one frequency inside the negative-$\mu$ band, but not at the same one.

**Step 2: two frequencies give two peaks.** Because the two conditions are not met at the same
frequency, $|T| = 1$ is reached at two nearby frequencies rather than one. With the cascade they are
5.520 and 5.593 GHz.

Tests: `test_double_peak_m3`.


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
