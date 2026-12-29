# Perturbed Pendulum with a Time-Dependent Phase

```@docs
GeometricProblems.PerturbedPendulumTimeDependent
```

## Dynamics

Hamilton's equations of motion are
```math
\dot{q} = p - A(t) \, q , \qquad
\dot{p} = - \omega^2 \sin(q) + A(t) \, p .
```

The right-hand side depends on time, so the trajectory in the phase space ``(q, p)`` can cross
itself. The figure shows the default problem over the time span ``(0, 50)``.

```@example
using GeometricProblems.PerturbedPendulumTimeDependent
using GeometricIntegrators: integrate, Gauss
using CairoMakie

sol = integrate(hodeproblem(; timespan = (0.0, 50.0)), Gauss(4))

fig = Figure()
ax = Axis(fig[1, 1]; xlabel = "q", ylabel = "p", title = "Trajectory in phase space")
lines!(ax, collect(sol.q[:, 1]), collect(sol.p[:, 1]))
fig
```

## Library functions

```@autodocs
Modules = [GeometricProblems.PerturbedPendulumTimeDependent]
Order   = [:constant, :type, :macro, :function]
```
