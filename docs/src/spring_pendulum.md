# Spring Pendulum

```@docs
GeometricProblems.SpringPendulum
```

## Dynamics

Hamilton's equations of motion are
```math
\dot{q} = \frac{p}{m} , \qquad
\dot{p}_1 = - K (r - l) \frac{q_1}{r} , \qquad
\dot{p}_2 = - K (r - l) \frac{q_2}{r} - m g .
```

With the default parameters ``m = l = g = 1`` and ``K = 1000`` the spring is stiff: it oscillates
along its length with an angular frequency of about ``\sqrt{K / m} \approx 31.6``, while small swings
about the pivot have an angular frequency of about ``\sqrt{g / l} = 1``. The mass starts at rest at
the height of the pivot, with the spring stretched by 5 %.

```@example
using GeometricProblems.SpringPendulum
using GeometricIntegrators: integrate, Gauss
using CairoMakie

sol = integrate(hodeproblem(), Gauss(4))

fig = Figure()
ax = Axis(fig[1, 1]; xlabel = "q₁", ylabel = "q₂", aspect = DataAspect(), title = "Trajectory of the mass")
lines!(ax, collect(sol.q[:, 1]), collect(sol.q[:, 2]))
fig
```

## Library functions

```@autodocs
Modules = [GeometricProblems.SpringPendulum]
Order   = [:constant, :type, :macro, :function]
```
