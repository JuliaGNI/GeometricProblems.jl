# Hénon–Heiles System

```@docs
GeometricProblems.HenonHeilesPotential
```

## Example

Integrating the default `hodeproblem()` with `ImplicitMidpoint()` traces a bounded orbit in the
``(q_1, q_2)`` configuration plane and keeps the Hamiltonian error bounded:

```@example henon_heiles
using GeometricProblems.HenonHeilesPotential
using GeometricEquations: parameters
using GeometricIntegrators: ImplicitMidpoint, integrate
using GeometricSolutions: compute_invariant_error
using CairoMakie

prob = hodeproblem(; timespan = (0.0, 100.0), timestep = 0.05)
sol = integrate(prob, ImplicitMidpoint())
pars = parameters(prob)
_, ΔH = compute_invariant_error(sol.t, sol.q, sol.p, pars, hamiltonian)

fig = Figure(size = (900, 360))

ax1 = Axis(fig[1, 1]; xlabel = "q₁", ylabel = "q₂", aspect = DataAspect(),
    title = "Hénon–Heiles orbit")
lines!(ax1, [q[1] for q in sol.q], [q[2] for q in sol.q])

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "relative error",
    title = "Energy error ΔH / H₀")
lines!(ax2, collect(sol.t), collect(ΔH))

fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.HenonHeilesPotential]
Order   = [:constant, :type, :macro, :function]
```
