# Hopf Normal Form

The **Hopf normal form** is the universal local model for a **supercritical Hopf bifurcation**,
in which a steady equilibrium loses stability as a control parameter ``\mu`` crosses zero and
gives birth to a small-amplitude, self-sustained periodic oscillation (limit cycle)
[brunton2016discovering](@cite). It describes the onset of oscillations across fluid instabilities,
chemical reactions, lasers, and biological oscillators.

## Equations of Motion

To support parametric trajectory learning and bifurcation sweeps in a single autonomous system,
the module augments the planar normal form with the bifurcation parameter ``\mu`` as a third
conserved state variable ``z = (x, y, \mu)^\top \in \mathbb{R}^3``:
```math
\begin{aligned}
    \dot{x} &= \mu x - \omega y - A x (x^2 + y^2) , \\
    \dot{y} &= \omega x + \mu y - A y (x^2 + y^2) , \\
    \dot{\mu} &= 0 ,
\end{aligned}
```
where ``\omega`` is the angular rotation frequency (default ``-1.0``) and ``A > 0`` is the cubic
saturation coefficient (default ``1.0``).

In polar coordinates ``x = r \cos\theta``, ``y = r \sin\theta``, the system decouples into
```math
\dot{r} = r \bigl(\mu - A r^2\bigr) , \qquad \dot{\theta} = \omega , \qquad \dot{\mu} = 0 .
```
The bifurcation parameter ``\mu`` is an exact invariant of the flow
([`GeometricProblems.HopfNormalForm.bifurcation_parameter`](@ref)). Its sign governs the
qualitative dynamics:
* ``\mu < 0``: the origin ``r = 0`` is a globally attracting stable spiral.
* ``\mu = 0``: critical algebraic decay ``\dot{r} = -A r^3`` toward the origin.
* ``\mu > 0``: the origin is unstable and all nonzero trajectories converge onto a stable circular
  limit cycle of radius ``r^* = \sqrt{\mu / A}``.

## Example

Integrating three trajectories spanning the subcritical (``\mu = -0.4``), critical (``\mu = 0``),
and supercritical (``\mu = 0.5``) regimes with `Gauss(2)` visualises the Hopf bifurcation surface
in ``(x, y, \mu)`` space:

```@example hopf_normal_form
using GeometricIntegrators: Gauss, integrate
using GeometricProblems.HopfNormalForm
using CairoMakie

sol_super = integrate(odeproblem([0.5, 0.0, 0.5]), Gauss(2))
sol_crit = integrate(odeproblem([0.5, 0.0, 0.0]), Gauss(2))
sol_sub = integrate(odeproblem([0.5, 0.0, -0.4]), Gauss(2))

fig = Figure(size = (850, 380))
ax1 = Axis3(fig[1, 1]; xlabel = "x", ylabel = "y", zlabel = "μ", title = "Phase portraits")
lines!(ax1, sol_sub.q[:, 1], sol_sub.q[:, 2], sol_sub.q[:, 3]; label = "μ = -0.4")
lines!(ax1, sol_crit.q[:, 1], sol_crit.q[:, 2], sol_crit.q[:, 3]; label = "μ = 0.0")
lines!(ax1, sol_super.q[:, 1], sol_super.q[:, 2], sol_super.q[:, 3]; label = "μ = 0.5")
Legend(fig[2, 1], ax1; orientation = :horizontal, framevisible = false)

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "state", title = "Default traces (μ = 0.5)")
lines!(ax2, sol_super.t, sol_super.q[:, 1]; label = "x(t)")
lines!(ax2, sol_super.t, sol_super.q[:, 2]; label = "y(t)")
axislegend(ax2)

fig
```

## Library Functions

```@docs
GeometricProblems.HopfNormalForm
```

```@autodocs
Modules = [GeometricProblems.HopfNormalForm]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

brunton2016discovering
```
