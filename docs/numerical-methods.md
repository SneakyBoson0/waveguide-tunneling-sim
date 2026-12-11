# Numerical methods

The physics in [physics.md](physics.md) is solved with three independent methods. Each one is checked against another one, or against an exact result, before it is used for a figure.

| Method | Used for | Code |
|---|---|---|
| Layered (single-mode) solver | Waveguide spectra and field profiles, slab transfer function | `layers.py`, `spectra.py` |
| Spectral reconstruction | Exact field of the lens | `spectral.py` |
| 2D finite differences (FDFD) | Waveguide with the real width steps, lens without approximations | `fdfd2d.py`, `geometries.py`, `extraction.py` |


## M1. Layered solver in practice

The algorithm is derived in Sections [2](physics.md#2-cascade-of-sections-transmission-and-reflection) and [6](physics.md#6-field-profiles) of the physics notes. Here are three practical points.

**Sampling near the resonance.** Without damping, $\mu_{xx}$ is infinite at $f_0$ and zero at $f_0 + \delta f$. At the zero, $\alpha_3 = Z_3 = 0$ and the interface formula divides by zero. A round frequency grid hits both values exactly, so any frequency within 1 kHz of them is moved up by 1 kHz.

**Peak positions.** The two peaks of the measured device are only about 73 MHz apart. Instead of a very fine grid, each local maximum $s_1$ (with neighbours $s_0$, $s_2$ on a grid of step $\Delta f$) is refined with the parabola through the three points. Write the parabola as $s(u) = s_1 + bu + cu^2$, with $u$ in grid steps. Fitting $u = -1, 0, 1$ gives $b = (s_2 - s_0)/2$ and $c = (s_0 - 2s_1 + s_2)/2$. The vertex is at

$$
\begin{aligned}
&u^{\ast} = -\frac{b}{2c} = \frac{1}{2}\,\frac{s_0 - s_2}{s_0 - 2 s_1 + s_2},
\\
&f_\text{peak} = f_1 + u^{\ast}\Delta f,
\\
&s_\text{peak} = s_1 - \tfrac14 (s_0 - s_2)\,u^{\ast} .
\end{aligned}
$$

**Matching frequencies.** The two conditions of Baena Eq. (6) are found separately with a root finder (Brent's method). With the default root of [Section 1.3](physics.md#13-choosing-the-root-of-α) they read $Z_2 + Z_3 = 0$ and $\alpha_2(l_2 + l_4) - \alpha_3 l_3 = 0$, because the growing root flips the signs of $\alpha_3$ and $Z_3$. In cutoff both impedances are imaginary, so only the imaginary part of $Z_2 + Z_3$ is solved for.

**Code**: `spectra.s21`, `spectra.refined_peaks`, `spectra.matching_conditions`.


## M2. Spectral reconstruction of the lens field

**Step 1: the source as a sum of plane waves.** A unit line source along $y$ at the origin solves $\nabla^2 u + k_0^2 u = -\delta(x)\delta(z)$. Under $e^{-i\omega t}$ the outgoing solution is $u = \tfrac{i}{4}H_0^{(1)}(k_0\rho)$. To expand it in plane waves, Fourier transform in $x$: $u = \frac{1}{2\pi}\int \tilde u(k_x, z)\,e^{ik_x x}\,dk_x$. Then $\partial_z^2\tilde u + \beta_0^2\tilde u = -\delta(z)$, with $\beta_0 = \sqrt{k_0^2 - k_x^2}$. The outgoing solution is $\tilde u = C e^{i\beta_0 |z|}$ with $\mathrm{Im}\,\beta_0 \ge 0$ (decaying for $|k_x| > k_0$). Integrate the equation across $z = 0$: the derivative must jump by $-1$. It goes from $-i\beta_0 C$ just below to $+i\beta_0 C$ just above, a jump of $2i\beta_0 C$. So $2i\beta_0 C = -1$, i.e. $C = i/(2\beta_0)$:

$$
\tilde u(k_x, z) = \frac{i}{2\beta_0}\,e^{i\beta_0 |z|}.
$$

**Step 2: the slab replaces a vacuum thickness d.** In vacuum, a plane wave travelling from $z = 0$ to $z$ picks up $e^{i\beta_0 z}$. With the slab between $d/2$ and $3d/2$ it travels $z - d$ in vacuum and crosses the slab with $t_\text{slab}$ ([Section 7](physics.md#7-transmission-through-a-slab-for-one-spatial-frequency)). Multiple reflections between source and slab are neglected, as in Marqués. Behind the slab:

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

**Step 5: where to stop.** The evanescent integral is cut at $k_x = 150\,k_0$, far beyond the resolution limit $k_{t,\max} \approx \ln(2/\delta)/d$ of [Section 7.4](physics.md#74-resolution-limit-with-losses-marqués-eq-10). Beyond that, $t_\text{slab}$ no longer amplifies and the factor $e^{i\beta_0(z-d)}$ kills the integrand.

**Step 6: image width.** The width of the image is the full width at half maximum (FWHM) of $|E|^2$ on the image plane $z = 2d$, found by linear interpolation where the normalized intensity crosses 0.5. The estimate $2\pi d/\ln(2/\delta)$ of Marqués Eq. (10) is a length scale, not a FWHM, so the two are compared in trend, not in value.

Units: lengths in wavelengths ($\lambda = 1$, $k_0 = 2\pi$).

**Code**: `spectral.field`, `spectral.image`, `spectral.fwhm`.


## M3. Two-dimensional finite differences (FDFD)

### M3.1 One equation for both problems

Both the waveguide (seen from the top) and the lens cross section obey

$$
\partial_x\!\left(a_x\,\partial_x u\right) + \partial_y\!\left(a_y\,\partial_y u\right) + k_0^2\,e\,u = -q .
\tag{M.1}
$$

- Waveguide: $u = E_z$, $a_x = 1/\mu_{yy}$, $a_y = 1/\mu_{xx}$, $e = \varepsilon$. This is [Eq. (1.3)](physics.md#11-maxwells-equations-for-a-field-along-z) with a source.
- Lens: $u = E_y$ (along the line source), $a_x = 1/\mu_{zz}$, $a_y = 1/\mu_{xx}$, $e = \varepsilon$, and the second coordinate plays the role of $z$.

### M3.2 Grid

The grid is uniform with step $h$. Materials live on **cells**, an array of shape $(N_x, N_y)$. Unknowns live on **nodes**, an array of shape $(N_x + 1, N_y + 1)$, with node $(i, j)$ at $(ih, jh)$. So every material interface runs along grid lines, and nodes sit on the interfaces.

### M3.3 Discretization by integrating over the dual cell

**Step 1: the dual cell.** Around node $(i, j)$ take the square $[x_{i-1/2}, x_{i+1/2}] \times [y_{j-1/2}, y_{j+1/2}]$ of side $h$. It overlaps the four cells that touch the node, a quarter of each.

**Step 2: integrate the x term.** By the fundamental theorem of calculus,

$$
\iint \partial_x(a_x\,\partial_x u)\,dx\,dy = \int_{y_{j-1/2}}^{y_{j+1/2}} \Big[a_x\,\partial_x u\Big]_{x_{i-1/2}}^{x_{i+1/2}} dy .
$$

On the right face $x = x_{i+1/2}$, $\partial_x u \approx (u_{i+1,j} - u_{i,j})/h$. That face crosses two cells, half its length in each, so $\int a_x\,dy = h \cdot \tfrac12(a_x^{\text{cell}\,1} + a_x^{\text{cell}\,2})$. Therefore **$a_x$ on an x-link is the mean of the two cells that share that link**. The same holds for $a_y$ on a y-link.

Physically, $a_x\partial_x u$ is proportional to $H_y$ ([Eq. (1.1)](physics.md#11-maxwells-equations-for-a-field-along-z)), which is tangential, and so continuous, across interfaces normal to $y$. Along the face it sees the two cells side by side, like two parallel conductances, which gives the arithmetic mean.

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

### M3.4 Metal walls (PEC)

On a perfect conductor the tangential $E$ vanishes, so $u = 0$ on and outside the metal (Dirichlet condition). Those nodes are simply removed from the system.

At a width step the wall changes position from one cell column to the next. A node is kept only if it lies **strictly inside** the guide in **both** cell columns next to it. This puts the metal faces of the steps (the short walls normal to $y$) on the right nodes, too.

**Walls on nodes.** Every wall must fall on a node, so on a uniform grid every width is a whole number of cells. For the values of $h$ we use the 24 mm guide is exact, but the 34.85 mm feed is rounded to the nearest multiple of $h$: 34.75 mm for $h = 0.25$ mm, and 34.8 mm for $h = 0.4$, 0.2 and 0.1 mm. The error is at most $h/2$ and disappears as $h \to 0$. In the single-mode model, a feed 0.1 mm narrower moves the peaks by about 0.3 MHz.

### M3.5 Open ends: perfectly matched layer (PML)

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

### M3.6 Sources

A discrete delta function is $1/h$ per dimension.

- **Waveguide:** a source row $q = \sin(\pi x/a)\,\delta(y - y_s)$ in the input feed launches the TE10 mode, so $q_{i,j_s} = \sin(\pi x_i/a)/h$.
- **Lens:** a point source $q = \delta(x)\delta(z)$ at the centre node, $q = 1/h^2$. In vacuum the solution is $\tfrac{i}{4}H_0^{(1)}(k_0\rho)$, the same normalization as in M2, so the two methods can be compared directly.

### M3.7 From the field to $S_{21}$ and $S_{11}$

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


## M4. How the methods check each other

- Layered solver: perfect tunneling, energy balance $|T|^2 + |R|^2 = 1$, independence from the root of $\alpha$, and agreement with the reference code to $2\times10^{-15}$.
- FDFD: the attenuation and phase of a mode in a uniform guide match $\alpha$ and $\beta$ from [Eq. (1.4)](physics.md#12-the-mode). Without width steps the problem is separable, so FDFD must reproduce the cascade. In vacuum it must reproduce the Green's function.
- Spectral method against FDFD for the lens.
- Grid convergence: the FDFD peaks and dip of the measured device are computed at $h$ = 0.4, 0.2 and 0.1 mm (all three build the feed as 34.8 mm, so only $h$ changes). Each halving of $h$ shrinks the change by about 3.5, as expected for a second-order scheme.
