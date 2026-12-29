# Uncoupled Nonlinear Oscillator

The **uncoupled nonlinear oscillator** consists of two uncoupled nonlinear pendula (cosine
oscillators) with independently chosen potential amplitudes ``\omega_1`` and ``\omega_2``. Physically, it
represents a pair of non-interacting anharmonic degrees of freedom whose individual energies
``H_1`` and ``H_2`` are conserved separately alongside the total energy ``H = H_1 + H_2``,
providing a clean multi-invariant test case for checking whether a numerical scheme or learned
Hamiltonian model preserves decoupled mode structure without spurious inter-mode energy transfer.

## Equations of Motion

```@docs
GeometricProblems.UncoupledNonlinearOscillator
```

## Example

Integrating the default two-degree-of-freedom system with `ImplicitMidpoint` traces the two
independent anharmonic phase portraits ``(q_1, p_1)`` and ``(q_2, p_2)`` and keeps the total
energy ``H`` as well as both individual mode energies ``H_1`` and ``H_2`` bounded:

```@example uncoupled_nonlinear_oscillator
using GeometricProblems.UncoupledNonlinearOscillator
using GeometricEquations: invariants, parameters
using GeometricIntegrators: ImplicitMidpoint, integrate
using GeometricSolutions: compute_invariant_error
using CairoMakie

prob = hodeproblem()
sol = integrate(prob, ImplicitMidpoint())
pars = parameters(prob)
_, ΔH = compute_invariant_error(sol.t, sol.q, sol.p, pars, invariants(prob)[:h])
_, ΔH₁ = compute_invariant_error(sol.t, sol.q, sol.p, pars, invariants(prob)[:h₁])
_, ΔH₂ = compute_invariant_error(sol.t, sol.q, sol.p, pars, invariants(prob)[:h₂])

fig = Figure(size = (950, 340))

ax1 = Axis(fig[1, 1]; xlabel = "q₁", ylabel = "p₁", title = "Mode 1 phase portrait")
lines!(ax1, [q[1] for q in sol.q], [p[1] for p in sol.p])

ax2 = Axis(fig[1, 2]; xlabel = "q₂", ylabel = "p₂", title = "Mode 2 phase portrait")
lines!(ax2, [q[2] for q in sol.q], [p[2] for p in sol.p])

ax3 = Axis(fig[1, 3]; xlabel = "t", ylabel = "relative error",
    title = "Total and mode energy errors")
lines!(ax3, collect(sol.t), collect(ΔH); label = "ΔH / H₀")
lines!(ax3, collect(sol.t), collect(ΔH₁); label = "ΔH₁ / H₁₀")
lines!(ax3, collect(sol.t), collect(ΔH₂); label = "ΔH₂ / H₂₀")
axislegend(ax3)

fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.UncoupledNonlinearOscillator]
Order   = [:constant, :type, :macro, :function]
```
