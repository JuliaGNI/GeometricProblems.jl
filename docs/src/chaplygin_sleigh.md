# Chaplygin Sleigh

```@docs
GeometricProblems.ChaplyginSleigh
```

## Example

Integrating the default initial condition (initial backward slide ``v_0 = -0.5`` with angular
velocity ``\omega_0 = 1.0``) with `Gauss(2)` traces the characteristic cusp-like reversal of the
center of mass in the plane as the sleigh turns around and approaches asymptotic straight-line
forward motion ``(v, \omega) \to (+\sqrt{2H / m}, 0)`` while conserving kinetic energy ``H``.
The constrained 6D formulation [`GeometricProblems.ChaplyginSleigh.daeproblem`](@ref) integrated
with `SymmetricProjection(Gauss(2))` reproduces the same trajectory while enforcing the no-slip
constraint to round-off:

```@example chaplygin_sleigh
using GeometricProblems.ChaplyginSleigh
using GeometricEquations: invariants, parameters
using GeometricIntegrators: Gauss, SymmetricProjection, integrate
using GeometricSolutions: compute_invariant_error
using CairoMakie

oprob = odeproblem()
pars = parameters(oprob)
sol = integrate(oprob, Gauss(2))

dprob = daeproblem(; timespan = (0.0, 5.0))
sol_dae = integrate(dprob, SymmetricProjection(Gauss(2)))

t = collect(sol.t)
x = collect([z[1] for z in sol.q])
y = collect([z[2] for z in sol.q])
v = collect([z[4] for z in sol.q])
ω = collect([z[5] for z in sol.q])
v_inf = sqrt(2 * hamiltonian(0.0, ChaplyginSleigh.z₀, pars) / pars.m)
_, ΔH = compute_invariant_error(sol.t, sol.q, pars, invariants(oprob)[:h])

fig = Figure(size = (1020, 340))

ax1 = Axis(fig[1, 1]; xlabel = "x", ylabel = "y", aspect = DataAspect(),
    title = "Center-of-mass trajectory")
lines!(ax1, x, y; label = "ODE")
lines!(ax1, collect([z[1] for z in sol_dae.q]), collect([z[2] for z in sol_dae.q]);
    linestyle = :dash, label = "DAE (t ≤ 5)")
axislegend(ax1; position = :rb)

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "velocity",
    title = "Asymptotic straight-line motion")
lines!(ax2, t, v; label = "v(t)")
lines!(ax2, t, ω; label = "ω(t)")
hlines!(ax2, [v_inf]; color = :black, linestyle = :dot, label = "√(2H/m)")
axislegend(ax2; position = :rc)

ax3 = Axis(fig[1, 3]; xlabel = "t", ylabel = "relative error",
    title = "Kinetic energy error ΔH / H₀")
lines!(ax3, t, collect(ΔH))

fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.ChaplyginSleigh]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

bloch2015nonholonomic
```
