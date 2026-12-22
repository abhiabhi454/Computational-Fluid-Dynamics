# Computational Fluid Dynamics – MATLAB solvers

Finite-difference / finite-volume CFD solvers written in MATLAB, from steady 1D convection–diffusion up to the 2D incompressible Navier–Stokes equations solved with a projection method.

![Double shear layer computed with the projection-method Navier–Stokes solver](docs/figures/ns_shear_layer_vorticity.png)

*Double shear layer (31×31 periodic grid, ν = 0.01) rolling up into vortices. Computed with the Navier–Stokes solver in `04_navier_stokes_projection/` (see Part 4).*

> **Context.** Team project (3 students, Group 8) for the course *Computational Fluid Dynamics* (Associate Professorship of Hydromechanics, TU Munich), assignments 1–5, summer semester 2025. The course supplied MATLAB templates with missing parts. The team filled in those parts and ran the numerical studies. Template author credits are kept in the file headers.

## Solvers at a glance

| Part | Equation | Space discretisation | Time integration | Test case(s) |
|---|---|---|---|---|
| 1 | steady 1D convection–diffusion | FD (upwind / central), FV (central) | – (direct linear solve) | Dirichlet φ(0)=0, φ(2π)=1, exact solution |
| 2 | unsteady 1D convection, convection–diffusion | FD central, periodic | explicit Euler, implicit Euler, Crank–Nicolson | travelling sine wave, exact solution |
| 3 | 2D convection–diffusion with variable transport velocity | FD central, doubly periodic | explicit Euler, low-storage RK3 | scalar patch in a vortex |
| 4 | 2D incompressible Navier–Stokes | FD central, collocated grid | RK3 + pressure projection (direct or Gauss–Seidel Poisson solve) | gravity-driven channel (Poiseuille), double shear layer |

---

## Part 1 – Steady 1D convection–diffusion

$$
-U_0\,\frac{d\phi}{dx} + \Gamma\,\frac{d^2\phi}{dx^2} = 0,\qquad x\in[0,2\pi],\qquad \phi(0)=0,\quad \phi(2\pi)=1
$$

$$
\phi_{\mathrm{ex}}(x)=\frac{e^{U_0x/\Gamma}-1}{e^{2\pi U_0/\Gamma}-1}
$$

* `steady_fd_upwind_vs_central.m`: finite differences. Diffusion is always central. Convection is either first-order upwind, $(\phi_i-\phi_{i-1})/\Delta x$, or second-order central, $(\phi_{i+1}-\phi_{i-1})/(2\Delta x)$. The script runs test cases with $U_0=\pm10$ on 5 and 51 points and a grid-convergence study (11 to 61 points).
* `steady_fv_central.m`: finite volumes with central interpolation of the convective face flux and one-sided gradients in the boundary cells. Same test cases, plus a convergence study (25, 51 and 101 cells).

**Stability.** The central scheme is free of oscillations only when the cell Péclet number $Pe_\Delta=|U_0|\Delta x/\Gamma<2$.

![Steady 1D: coarse vs fine grid](docs/figures/1d_steady_peclet_cases.png)

![Steady 1D: grid convergence](docs/figures/1d_steady_convergence.png)

What the runs show:
* At $Pe_\Delta=15.7$ (5 points) both central schemes oscillate strongly. Upwind stays bounded but smears the boundary layer. At $Pe_\Delta=1.26$ (51 points) the FD schemes capture the boundary layer at $x=2\pi$.
* The fitted log-log slope of the relative error at $x=\pi$ is **0.99 for FD upwind** and **2.01 for FD central**, matching the expected orders 1 and 2.
* The FV script converges at an observed order of **1.03**, not 2. It treats the values as nodal (plotted at `linspace(0,2π,N)`), while its boundary conditions are written for faces half a cell outside. We think this mismatch is the cause, but did not investigate further.

## Part 2 – Unsteady 1D convection and convection–diffusion

$$
\frac{\partial\phi}{\partial t} = -U_0\frac{\partial\phi}{\partial x} + \Gamma\frac{\partial^2\phi}{\partial x^2},\qquad
\phi(x,0)=\sin x\ \text{(periodic on } [0,2\pi]),\qquad
\phi_{\mathrm{ex}} = e^{-\Gamma t}\sin(x-U_0t)
$$

* `convection_explicit_euler.m` and `convection_implicit_euler.m` solve pure convection ($\Gamma=0$) with central differences and explicit or implicit Euler.
* `convdiff_crank_nicolson.m` solves convection–diffusion with central differences and Crank–Nicolson.

The scripts are interactive. They ask for $U_0$ (and Γ), the number of points and Δt, then animate 1000 steps and pause every 50 steps.

**Stability.** For central differences with explicit Euler, the amplification factor is $|G|=\sqrt{1+(\mathrm{CFL}\,\sin k\Delta x)^2}>1$, so the scheme is unconditionally unstable for pure convection. Implicit Euler is unconditionally stable but dissipative. Crank–Nicolson is unconditionally stable and second order in time.

![Unsteady 1D: explicit vs implicit Euler vs Crank-Nicolson](docs/figures/1d_unsteady_time_schemes.png)

What the runs show ($U_0=1$, 50 points):
* With Δt = 0.01 (CFL 0.078), at t = 10 explicit Euler has grown to max|φ| = 1.051 and implicit Euler has decayed to 0.951. The exact amplitude is 1.
* With Δt = 0.1 (CFL 0.78), at t = 20 explicit Euler has diverged (max|φ| ≈ 1.6·10⁴). Implicit Euler stays bounded but keeps only 0.372 of the amplitude and lags in phase.
* With Crank–Nicolson (Γ = 0.1, Δt = 0.01), the maximum error at t = 10 is 1.0·10⁻².

## Part 3 – 2D convection–diffusion with variable velocity (RK3)

$$
\frac{\partial u}{\partial t} = -\left(u_{tr}\frac{\partial u}{\partial x}+v_{tr}\frac{\partial u}{\partial y}\right) + \nu\nabla^2 u \qquad (\text{same equation for } v)
$$

Here $u$ and $v$ are passive scalars, transported by a prescribed, spatially varying velocity field $(u_{tr},v_{tr})$ that forms a vortex. Space uses central differences with periodic boundaries in both directions.

* `rhs_2d_condiff_var.m` builds the right-hand side.
* `rk_2d_condiff_var.m` implements Williamson's low-storage third-order Runge–Kutta scheme (stage weights 1/3, 15/16, 8/15; memory coefficients −5/9, −153/128).
* `euler_2d_condiff_var.m` is the explicit Euler reference.

![2D RK3 on a 150x150 grid](docs/figures/2d_rk3_fine_150x150.png)

| RK3, 80×80, CFL ≈ 0.6: stable | Explicit Euler, same settings: unstable |
|---|---|
| ![RK3 coarse](docs/figures/2d_rk3_coarse_80x80_cfl0.6.png) | ![Euler coarse](docs/figures/2d_euler_coarse_80x80_cfl0.6_unstable.png) |

These three figures come from the team's course runs. Grid, Δt, ν, Péclet number and CFL number are printed in each image. At CFL ≈ 0.6 on the 80×80 grid, RK3 advects and diffuses the patch smoothly, while explicit Euler diverges within the first few hundred steps.

> **Not runnable stand-alone.** `main_2d_condiff_var.m` calls the course-provided helpers `build_structs`, `set_params`, `initialize` and `timeint` for the `TWOD_CONDIFF_VAR` case, and these are not in this repository. Helpers with the same names exist in Part 4, but they are the Navier–Stokes versions and fail for this case. `rhs_2d_condiff_var.m` also uses `diffusion_u.m` and `diffusion_v.m`, which live in Part 4. The kernels are kept for reference.

## Part 4 – 2D incompressible Navier–Stokes (projection method)

$$
\frac{\partial \mathbf u}{\partial t} + (\mathbf u\cdot\nabla)\mathbf u = -\frac{1}{\rho}\nabla p + \nu\nabla^2\mathbf u + \mathbf g,\qquad \nabla\cdot\mathbf u = 0
$$

**Method** (one time step in `timeint.m`):
1. **Provisional velocity** $\hat{\mathbf u}$. Convection, diffusion, the current pressure gradient and gravity are advanced with low-storage RK3 (`rhs_ns.m`, `runge_kutta_2d_vec.m`). All derivatives are second-order central differences on a collocated grid.
2. **Pressure correction.** Solve $\dfrac{\Delta t}{\rho}\nabla^2\delta p = \nabla\cdot\hat{\mathbf u}$ with a 5-point Laplacian, using either:
   * `direct_press_corr.m`: the matrix is built and inverted once in `initialize.m` (with $\delta p$ pinned at one point) and reused every step, or
   * `gauss_seidel.m`: Gauss–Seidel iteration until $\max|\delta p^{k+1}-\delta p^{k}|<\mathrm{tol}$ (at most 1000 iterations).
3. **Projection** (`project.m`). $p\leftarrow p+\delta p$ and $\mathbf u\leftarrow\hat{\mathbf u}-\dfrac{\Delta t}{\rho}\nabla\delta p$. Then `div_cal.m` and `div_check.m` report the maximum divergence.

**Test cases** (`infile_channel.mat`, `infile_shear.mat`):
* **Channel:** 10 × 2 domain, 21×11 grid, periodic in x, no-slip walls at y = 0 and y = 2, driven by a body force g = 9.81 in x. ν = 1, ρ = 1, Δt = 0.0025.
* **Shear layer:** 2π × 2π domain, 31×31 grid, periodic in both directions. The initial state is two tanh shear layers in u plus a small sinusoidal perturbation in v. ν = 0.01, ρ = 1, Δt = 0.001.

### Channel flow: validation against Poiseuille flow

The direct solver was run for 2000 steps (t = 5):
* The centre-line velocity converges to **4.9050**. The analytical Poiseuille value is $gH^2/(8\nu)=4.905$.
* The mid-channel profile deviates from the parabola by at most 2.5·10⁻⁵ (5·10⁻⁶ relative).
* The centre-line velocity is within 1 % of its final value after 758 steps (t ≈ 1.9).

![Channel flow vs Poiseuille](docs/figures/ns_channel_poiseuille.png)

### Shear layer

The two tanh shear layers are unstable: the small sinusoidal perturbation in v grows, and the layers roll up into vortices (vorticity field in the figure at the top of this page; 31×31 grid, ν = 0.01).

### Gauss–Seidel pressure solver

On the shear layer (300 steps), the mean number of Gauss–Seidel iterations per step was 1.53, 3.04 and 7.19 for tol = 10⁻⁴, 10⁻⁵ and 10⁻⁶. Almost all the work happens in the first few steps: 81, 139 and 198 iterations in step 1. After that the provisional field is already close to divergence-free.

![Gauss-Seidel iterations per time step](docs/figures/ns_gauss_seidel_iterations.png)

`main_navier_stokes.m` also contains a cost comparison between the direct and Gauss–Seidel solvers (`running_cost_comparison = true`). It sweeps grids from 20² to 100² and was not re-run here.

### Known limitation: collocated grid

The Poisson operator is a compact 5-point Laplacian, but the divergence and gradient use wide central differences. Two consequences follow:
* The projected field is not divergence-free to machine precision. On the shear layer the maximum divergence after projection stays around 10⁻⁶–10⁻⁷ even with tol = 10⁻⁶.
* Odd and even grid points are decoupled, so checkerboard pressure modes are possible.

The team studied this, and the Rhie–Chow interpolation fix, in assignment 4. That Rhie–Chow version is **not** in this repository; `div_cal.m` is the plain central-difference version.

---

## How to run

The code is plain MATLAB and needs no toolboxes. Run every script from its own folder. The checks for this README were run with GNU Octave 9.2.

| Part | Folder | Entry point | Notes |
|---|---|---|---|
| 1 | `01_convection_diffusion_1d_steady/` | `steady_fd_upwind_vs_central`, `steady_fv_central` | non-interactive, a few seconds |
| 2 | `02_convection_diffusion_1d_unsteady/` | `convection_explicit_euler`, `convection_implicit_euler`, `convdiff_crank_nicolson` | interactive prompts, e.g. U0 = 1, 50 points, dt = 0.01 |
| 3 | `03_convection_diffusion_2d_rk3/` | – | kernels only, see the note in Part 3 |
| 4 | `04_navier_stokes_projection/` | `main_navier_stokes` | default: channel, 21×11, 200 steps, Gauss–Seidel. Set `running_cost_comparison` or `tolerance_comparison` to `true` for the solver studies |

```matlab
cd 04_navier_stokes_projection
main_navier_stokes   % final pressure contours + velocity vectors
```

To run another case, change the parameters in `main_navier_stokes.m` (infile, grid, Δt, ν, number of steps, `solver = "direct"` or `"iterative"`).

## Repository structure

```
01_convection_diffusion_1d_steady/     FD upwind/central and FV central, steady 1D
02_convection_diffusion_1d_unsteady/   explicit/implicit Euler, Crank–Nicolson, periodic 1D
03_convection_diffusion_2d_rk3/        RHS + RK3/Euler kernels, 2D variable-velocity transport
04_navier_stokes_projection/           projection-method Navier–Stokes solver
    main_navier_stokes.m               driver: single run / cost study / GS tolerance study
    timeint.m  rhs_ns.m  runge_kutta_2d_vec.m  diffusion_u.m  diffusion_v.m
    direct_press_corr.m  gauss_seidel.m  project.m  div_cal.m  div_check.m
    initialize.m  set_params.m  build_structs.m
    infile_channel.mat  infile_shear.mat   case parameters
    gs_stats.mat                       Gauss–Seidel statistics saved from an earlier run (not read by any script)
docs/figures/                          figures used in this README
```

## Limitations

* Coursework code built on course templates. The loop-based implementation favours readability over speed.
* Part 1: the "upwind" stencil is a fixed backward difference, so it is only upwind for $U_0>0$. The FV variant converges at first order (see above).
* Part 2: interactive scripts only, with no batch or parameter-file mode.
* Part 3: incomplete in this repository (driver helpers missing).
* Part 4: collocated grid without Rhie–Chow coupling, uniform Cartesian grids, fixed Δt (no CFL-based step control).
* No automated tests. Verification is by comparison with the analytical solutions above.
