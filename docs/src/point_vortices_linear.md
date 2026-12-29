# Planar Point Vortices with Linear One-Form

The classical **Helmholtz–Kirchhoff point-vortex system** models ``N`` singular vortex filaments
with vorticity field ``\omega(\mathbf{x}, t) = \sum_{i=1}^N \Gamma_i \delta(\mathbf{x} - \mathbf{x}_i(t))``
in a two-dimensional inviscid, incompressible fluid. By the Biot–Savart law, each vortex moves
with the velocity induced by all other vortices, conserving the interaction Hamiltonian ``H``,
the total linear impulse ``\sum_i \Gamma_i \mathbf{x}_i``, and the angular impulse
``I = \frac{1}{2}\sum_i \Gamma_i \|\mathbf{x}_i\|^2``. For ``N \le 3`` vortices the system is
completely integrable, whereas for ``N \ge 4`` it generically exhibits chaotic advection.

## Equations of Motion

```@docs
GeometricProblems.PointVorticesLinear
```

## Two-Vortex Default System

Integrating the default two-vortex problem traces the (co-rotating) paths of the two vortices:

```@example
using GeometricProblems.PointVorticesLinear
using GeometricIntegrators: integrate, ImplicitMidpoint
using CairoMakie

sol = integrate(odeproblem(), ImplicitMidpoint())

fig = Figure()
ax = Axis(fig[1, 1]; xlabel = "x", ylabel = "y", aspect = DataAspect(), title = "Point vortices (linear one-form)")
lines!(ax, sol.q[:, 1], sol.q[:, 2]; label = "vortex 1")
lines!(ax, sol.q[:, 3], sol.q[:, 4]; label = "vortex 2")
axislegend(ax)
fig
```

## General ``N``-Vortex Poisson and Darboux Formulations

For ``N \ge 2`` vortices with nonzero circulations ``\Gamma = (\Gamma_1, \dots, \Gamma_N)``
passed via `parameters = (Γ = ...,)`, the module provides:

* [`GeometricProblems.PointVorticesLinear.poissonodeproblem`](@ref): a constant-bracket `PoissonODEProblem` on
  ``z = (x_1, y_1, \dots, x_N, y_N)`` with block-diagonal skew-symmetric Poisson matrix
  [`GeometricProblems.PointVorticesLinear.poisson_matrix`](@ref) ``P`` and gradient `dH`;
* [`GeometricProblems.PointVorticesLinear.hodeproblem`](@ref): a canonical `HODEProblem` in Darboux coordinates
  ``Q_i = y_i``, ``P_i = \Gamma_i x_i``, which works for any nonzero signs of ``\Gamma_i``.

The example below constructs a three-vortex `PoissonODEProblem` with asymmetric circulations
``\Gamma = (2.0, -1.0, 1.5)`` and integrates it:

```@example point_vortices_3
using GeometricProblems.PointVorticesLinear
using GeometricEquations: ODEProblem
using GeometricIntegrators: integrate, ImplicitMidpoint
using CairoMakie

Γ = [2.0, -1.0, 1.5]
z₀ = [0.8, 0.0, -0.5, 0.6, -0.2, -0.7]
pprob = poissonodeproblem(z₀; timespan = (0.0, 10.0), timestep = 0.01, parameters = (Γ = Γ,))
sol = integrate(convert(ODEProblem, pprob), ImplicitMidpoint())

fig = Figure()
ax = Axis(fig[1, 1]; xlabel = "x", ylabel = "y", aspect = DataAspect(),
    title = "Three point vortices (PoissonODEProblem)")
for i in 1:3
    lines!(ax, [q[2i - 1] for q in sol.q], [q[2i] for q in sol.q]; label = "vortex $i (Γ = $(Γ[i]))")
end
axislegend(ax)
fig
```

## Library functions

```@autodocs
Modules = [GeometricProblems.PointVorticesLinear]
Order   = [:constant, :type, :macro, :function]
```
