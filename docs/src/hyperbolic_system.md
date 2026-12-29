# Hyperbolic System

The two-dimensional hyperbolic system relaxes rapidly onto the parabolic slow manifold
``y = x^2`` and then decays slowly toward the origin along it:

```@example hyperbolic_system
using GeometricIntegrators: Gauss, integrate
using GeometricProblems.HyperbolicSystem
using CairoMakie

sol = integrate(odeproblem(), Gauss(2))
xs = range(0.0, 1.05; length = 200)

fig = Figure(size = (800, 350))
ax1 = Axis(fig[1, 1]; xlabel = "x", ylabel = "y", title = "Phase portrait")
lines!(ax1, xs, xs .^ 2; linestyle = :dash, label = "y = x²")
lines!(ax1, sol.q[:, 1], sol.q[:, 2]; label = "trajectory")
axislegend(ax1; position = :lt)

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "state", title = "Time traces")
lines!(ax2, sol.t, sol.q[:, 1]; label = "x(t)")
lines!(ax2, sol.t, sol.q[:, 2]; label = "y(t)")
axislegend(ax2)

fig
```

## Library functions

```@docs
GeometricProblems.HyperbolicSystem
```

```@autodocs
Modules = [GeometricProblems.HyperbolicSystem]
Order   = [:constant, :type, :macro, :function]
```
