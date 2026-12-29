# Perturbed Pendulum

```@docs
GeometricProblems.PerturbedPendulum
```

## Example

Integrating the non-separable perturbed pendulum with `ImplicitMidpoint()` traces a closed
phase-space orbit and keeps the Hamiltonian error bounded:

```@example perturbed_pendulum
using GeometricProblems.PerturbedPendulum
using GeometricEquations: parameters
using GeometricIntegrators: ImplicitMidpoint, integrate
using GeometricSolutions: compute_invariant_error
using CairoMakie

prob = hodeproblem(; timespan = (0.0, 40.0), timestep = 0.05)
sol = integrate(prob, ImplicitMidpoint())
pars = parameters(prob)
_, ΔH = compute_invariant_error(sol.t, sol.q, sol.p, pars, hamiltonian)

fig = Figure(size = (900, 360))

ax1 = Axis(fig[1, 1]; xlabel = "q", ylabel = "p", title = "Perturbed pendulum phase portrait")
lines!(ax1, [q[1] for q in sol.q], [p[1] for p in sol.p])

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "relative error",
    title = "Energy error ΔH / H₀")
lines!(ax2, collect(sol.t), collect(ΔH))

fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.PerturbedPendulum]
Order   = [:constant, :type, :macro, :function]
```
