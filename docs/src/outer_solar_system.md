# Outer Solar System

```@docs
GeometricProblems.OuterSolarSystem
```

## Example

Integrating the six-body outer solar system (Sun, Jupiter, Saturn, Uranus, Neptune, and Pluto)
over 12,000 days with `ImplicitMidpoint()` shows the planetary trajectories in the ecliptic
plane alongside the bounded Hamiltonian error:

```@example outer_solar_system
using GeometricProblems.OuterSolarSystem
using GeometricEquations: parameters
using GeometricIntegrators: ImplicitMidpoint, integrate
using GeometricSolutions: compute_invariant_error
using CairoMakie

prob = hodeproblem(; timespan = (0.0, 12000.0), timestep = 10.0)
sol = integrate(prob, ImplicitMidpoint())
pars = parameters(prob)
_, ΔH = compute_invariant_error(sol.t, sol.q, sol.p, pars, hamiltonian)

names = ("Jupiter", "Saturn", "Uranus", "Neptune", "Pluto")

fig = Figure(size = (920, 380))

ax1 = Axis(fig[1, 1]; xlabel = "x [A.U.]", ylabel = "y [A.U.]", aspect = DataAspect(),
    title = "Outer solar system orbits (12,000 days)")
scatter!(ax1, [0.0], [0.0]; color = :orange, markersize = 10, label = "Sun")
for (idx, name) in enumerate(names)
    body = idx + 1
    xs = [q[3 * body - 2] for q in sol.q]
    ys = [q[3 * body - 1] for q in sol.q]
    lines!(ax1, xs, ys; label = name)
end
axislegend(ax1; position = :lt)

ax2 = Axis(fig[1, 2]; xlabel = "t [days]", ylabel = "relative error",
    title = "Energy error ΔH / H₀")
lines!(ax2, collect(sol.t), collect(ΔH))

fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.OuterSolarSystem]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

hairer2006geometric
```
