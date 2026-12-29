# Fermi–Pasta–Ulam Problem

```@docs
GeometricProblems.FermiPastaUlam
```

## Example

Integrating the default Hairer–Lubich–Wanner chain (``m = 3`` stiff springs, ``\omega = 50``)
with `ImplicitMidpoint()` reproduces the slow energy exchange among the individual stiff
harmonic springs ``I_1, I_2, I_3`` while keeping the total stiff energy
``I = I_1 + I_2 + I_3`` nearly constant (adiabatic invariant) and the total Hamiltonian ``H``
bounded:

```@example fermi_pasta_ulam
using GeometricProblems.FermiPastaUlam
using GeometricEquations: invariants, parameters
using GeometricIntegrators: ImplicitMidpoint, integrate
using GeometricSolutions: compute_invariant_error
using CairoMakie

prob = hodeproblem()
sol = integrate(prob, ImplicitMidpoint())
pars = parameters(prob)

t = collect(sol.t)
I₁ = collect([stiff_energy(sol.t[k], sol.q[k], sol.p[k], pars, 1) for k in eachindex(sol.t)])
I₂ = collect([stiff_energy(sol.t[k], sol.q[k], sol.p[k], pars, 2) for k in eachindex(sol.t)])
I₃ = collect([stiff_energy(sol.t[k], sol.q[k], sol.p[k], pars, 3) for k in eachindex(sol.t)])
Itot = collect([total_stiff_energy(sol.t[k], sol.q[k], sol.p[k], pars) for k in eachindex(sol.t)])
_, ΔH = compute_invariant_error(sol.t, sol.q, sol.p, pars, invariants(prob)[:h])

fig = Figure(size = (950, 360))

ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "stiff spring energy",
    title = "Energy exchange and adiabatic invariant I")
lines!(ax1, t, I₁; label = "I₁")
lines!(ax1, t, I₂; label = "I₂")
lines!(ax1, t, I₃; label = "I₃")
lines!(ax1, t, Itot; color = :black, linestyle = :dash, label = "I = I₁ + I₂ + I₃")
axislegend(ax1; position = :rc)

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "relative error",
    title = "Total Hamiltonian error ΔH / H₀")
lines!(ax2, t, collect(ΔH))

fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.FermiPastaUlam]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

hairer2006geometric
```
