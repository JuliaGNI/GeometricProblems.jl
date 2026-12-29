# Van der Pol Oscillator

The Van der Pol oscillator is a two-dimensional self-excited oscillator whose trajectories from
both inside and outside converge onto a unique attracting limit cycle for ``\mu > 0``:

```@example van_der_pol_oscillator
using GeometricIntegrators: Gauss, integrate
using GeometricProblems.VanDerPolOscillator
using CairoMakie

sol = integrate(odeproblem(), Gauss(2))
sol_inner = integrate(odeproblem([0.2, 0.0]), Gauss(2))

fig = Figure(size = (800, 350))
ax1 = Axis(fig[1, 1]; xlabel = "x", ylabel = "y", title = "Phase portrait")
lines!(ax1, sol.q[:, 1], sol.q[:, 2]; label = "q₀ = [2.0, 0.0]")
lines!(ax1, sol_inner.q[:, 1], sol_inner.q[:, 2]; label = "q₀ = [0.2, 0.0]")
axislegend(ax1; position = :lb)

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "state", title = "Time traces")
lines!(ax2, sol.t, sol.q[:, 1]; label = "x(t)")
lines!(ax2, sol.t, sol.q[:, 2]; label = "y(t)")
axislegend(ax2)

fig
```

## Library functions

```@docs
GeometricProblems.VanDerPolOscillator
```

```@autodocs
Modules = [GeometricProblems.VanDerPolOscillator]
Order   = [:constant, :type, :macro, :function]
```
