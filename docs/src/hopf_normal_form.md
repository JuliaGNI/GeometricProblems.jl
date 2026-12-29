# Hopf Normal Form

The augmented parametric Hopf normal form carries the bifurcation parameter ``\mu`` as a third
conserved state component, transitioning from a stable spiral for ``\mu < 0`` to a stable limit
cycle of radius ``\sqrt{\mu / A}`` for ``\mu > 0``:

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

## Library functions

```@docs
GeometricProblems.HopfNormalForm
```

```@autodocs
Modules = [GeometricProblems.HopfNormalForm]
Order   = [:constant, :type, :macro, :function]
```
