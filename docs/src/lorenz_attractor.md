# Lorenz Attractor in 3d

The **Lorenz system** is a landmark three-dimensional dissipative ODE derived by Edward Lorenz
[lorenz1963deterministic](@cite) as a severely truncated three-mode Galerkin approximation of
two-dimensional **Rayleigh–Bénard atmospheric convection** in a fluid layer heated uniformly from
below and cooled from above. It is the archetype of **deterministic chaos**: bounded, aperiodic
motion exhibiting extreme sensitivity to initial conditions on a fractal strange attractor.

## Physics and Equations of Motion

The state ``(x, y, z)^\top \in \mathbb{R}^3`` represents three physical amplitudes of the
convective roll:
* ``x``: intensity of the convective overturning motion;
* ``y``: horizontal temperature difference between ascending and descending fluid currents;
* ``z``: distortion of the vertical temperature profile from linearity.

The governing equations are
```math
\begin{aligned}
    \dot{x} &= \sigma (y - x) , \\
    \dot{y} &= x (\rho - z) - y , \\
    \dot{z} &= x y - \beta z ,
\end{aligned}
```
where ``\sigma`` is the **Prandtl number** (ratio of kinematic viscosity to thermal diffusivity,
default ``10``), ``\rho`` is the **reduced Rayleigh number** (proportional to the imposed
temperature gradient, default ``28``), and ``\beta`` is a **geometric aspect-ratio factor**
(default ``8/3``).

The system is strongly **dissipative** and carries no Hamiltonian or symplectic structure: its
phase-space divergence is constant and strictly negative,
```math
\nabla \cdot v = -(\sigma + 1 + \beta) < 0 ,
```
so any volume of initial conditions shrinks exponentially at rate ``e^{-(\sigma + 1 + \beta) t}``
onto a zero-volume attracting set. For ``0 < \rho < 1`` the conduction state ``(0, 0, 0)`` is
globally stable; for ``\rho > 1`` two symmetric steady convective rolls appear at
``(\pm\sqrt{\beta(\rho - 1)}, \pm\sqrt{\beta(\rho - 1)}, \rho - 1)``; and when
``\sigma > \beta + 1``, above the critical Rayleigh number
``\rho_c = \sigma(\sigma + \beta + 3) / (\sigma - \beta - 1)`` (``\rho_c \approx 24.74`` at the
classic parameters) all three equilibria are unstable and trajectories wander chaotically between
the two butterfly wings of the strange attractor.

## Example

Integrating the default problem with `ImplicitMidpoint()` traces the classic two-lobed Lorenz
strange attractor:

```@example lorenz_attractor
using GeometricProblems.LorenzAttractor
using GeometricIntegrators: integrate, ImplicitMidpoint
using CairoMakie

sol = integrate(odeproblem(; timespan = (0.0, 40.0), timestep = 0.01), ImplicitMidpoint())
plot_phase_portrait(sol)
```

## Library Functions

```@docs
GeometricProblems.LorenzAttractor
```

```@autodocs
Modules = [GeometricProblems.LorenzAttractor]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

lorenz1963deterministic
```
