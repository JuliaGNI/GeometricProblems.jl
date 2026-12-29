# Heavy Top

```@docs
GeometricProblems.HeavyTop
```

## Example

Integrating [`GeometricProblems.HeavyTop.poissonodeproblem`](@ref) via
`convert(ODEProblem, pprob)` with `ImplicitMidpoint()` traces the trajectory of the body-frame
gravity vector ``\Gamma(t)`` on the unit sphere ``S^2``. Because the Hamiltonian ``H`` is
quadratic-plus-linear and both Casimirs ``C_1 = \frac{1}{2}\|\Gamma\|^2`` and
``C_2 = \Pi \cdot \Gamma`` are quadratic, `ImplicitMidpoint()` preserves all three invariants to
machine precision:

```@example heavy_top
using GeometricProblems.HeavyTop
using GeometricEquations: ODEProblem, invariants, parameters
using GeometricIntegrators: ImplicitMidpoint, integrate
using GeometricSolutions: compute_invariant_error
using CairoMakie

pprob = poissonodeproblem()
pars = parameters(pprob)
sol = integrate(convert(ODEProblem, pprob), ImplicitMidpoint())

_, ΔH = compute_invariant_error(sol.t, sol.q, pars, invariants(pprob)[:h])
_, ΔC₁ = compute_invariant_error(sol.t, sol.q, pars, invariants(pprob)[:c₁])
_, ΔC₂ = compute_invariant_error(sol.t, sol.q, pars, invariants(pprob)[:c₂])

Γ₁ = [z[4] for z in sol.q]
Γ₂ = [z[5] for z in sol.q]
Γ₃ = [z[6] for z in sol.q]

fig = Figure(size = (960, 400))

ax1 = Axis3(fig[1, 1]; xlabel = "Γ₁", ylabel = "Γ₂", zlabel = "Γ₃",
    title = "Gravity axis Γ(t) on S²")
n = 40
u = range(-π, π; length = n)
v = range(0, π; length = n)
surface!(ax1, cos.(u) * sin.(v)', sin.(u) * sin.(v)', ones(n) * cos.(v)';
    alpha = 0.25, colormap = [:lightgray, :lightgray], shading = NoShading)
lines!(ax1, Γ₁, Γ₂, Γ₃; linewidth = 2)

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "relative error",
    title = "Energy and Casimir conservation")
t = collect(sol.t)
lines!(ax2, t, collect(ΔH); label = "ΔH / H₀")
lines!(ax2, t, collect(ΔC₁); label = "ΔC₁ / C₁₀")
lines!(ax2, t, collect(ΔC₂); label = "ΔC₂ / C₂₀")
axislegend(ax2)

fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.HeavyTop]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

marsden1999introduction
```
