# Inner Solar System

The **inner solar system** models the mutual Newtonian gravitational dynamics of the Sun and the
four terrestrial planets—Mercury, Venus, the Earth–Moon barycenter, and Mars—in three-dimensional
space. Because Mercury completes an orbit every ``\approx 88`` days while Mars takes
``\approx 687`` days, the system spans an order of magnitude in orbital timescales and tests
symplectic integrators on realistic celestial mechanics with exact energy, linear-momentum, and
angular-momentum conservation.

## Equations of Motion

```@docs
GeometricProblems.InnerSolarSystem
```

Hamilton's canonical equations of motion read
```math
\dot{q}_i = \frac{p_i}{m_i} , \qquad
\dot{p}_i = -G \sum_{\substack{j = 1 \\ j \neq i}}^{5} m_i m_j \frac{q_i - q_j}{\|q_i - q_j\|^3}
\qquad (i = 1, \dots, 5) .
```

## Example

Integrating the default five-body inner solar system over 700 days with `ImplicitMidpoint()`
traces complete orbits of Mercury, Venus, the Earth–Moon barycenter, and Mars while keeping
the total energy error bounded:

```@example inner_solar_system
using GeometricProblems.InnerSolarSystem
using GeometricEquations: invariants, parameters
using GeometricIntegrators: ImplicitMidpoint, integrate
using GeometricSolutions: compute_invariant_error
using CairoMakie

prob = hodeproblem()
sol = integrate(prob, ImplicitMidpoint())
pars = parameters(prob)
_, ΔH = compute_invariant_error(sol.t, sol.q, sol.p, pars, invariants(prob)[:h])

names = ("Mercury", "Venus", "Earth–Moon", "Mars")

fig = Figure(size = (920, 380))

ax1 = Axis(fig[1, 1]; xlabel = "x [A.U.]", ylabel = "y [A.U.]", aspect = DataAspect(),
    title = "Inner solar system orbits (700 days)")
scatter!(ax1, [0.0], [0.0]; color = :orange, markersize = 10, label = "Sun")
for (idx, name) in enumerate(names)
    body = idx + 1
    xs = [q[3 * body - 2] for q in sol.q]
    ys = [q[3 * body - 1] for q in sol.q]
    lines!(ax1, xs, ys; label = name)
end
axislegend(ax1; position = :rt)

ax2 = Axis(fig[1, 2]; xlabel = "t [days]", ylabel = "relative error",
    title = "Energy error ΔH / H₀")
lines!(ax2, collect(sol.t), collect(ΔH))

fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.InnerSolarSystem]
Order   = [:constant, :type, :macro, :function]
```
