# Hyperbolic System

For ``\lambda \neq 2\mu``, the two-dimensional hyperbolic system has the parabolic invariant slow
manifold ``y = \frac{\lambda}{\lambda - 2\mu} x^2`` (approached by the ``y``-nullcline ``y = x^2``
in the fast-relaxation limit ``|\lambda| \gg |\mu|``); trajectories relax rapidly onto the slow
manifold and then decay slowly toward the origin along it:

```@example hyperbolic_system
using GeometricIntegrators: Gauss, integrate
using GeometricProblems.HyperbolicSystem
using CairoMakie

params = default_parameters()
sol = integrate(odeproblem(; parameters = params), Gauss(2))
xs = range(0.0, 1.05; length = 200)
c = params.λ / (params.λ - 2 * params.μ)

fig = Figure(size = (800, 350))
ax1 = Axis(fig[1, 1]; xlabel = "x", ylabel = "y", title = "Phase portrait")
lines!(ax1, xs, c .* xs .^ 2; linestyle = :dash, label = "y = (λ / (λ - 2μ)) x²")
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
