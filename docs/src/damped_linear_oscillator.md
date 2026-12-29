# Damped Linear Oscillator

The damped linear oscillator is a two-dimensional dissipative linear system whose trajectories
spiral exponentially toward the origin for ``\alpha < 0``:

```@example damped_linear_oscillator
using GeometricIntegrators: Gauss, integrate
using GeometricProblems.DampedLinearOscillator
using CairoMakie

sol = integrate(odeproblem(), Gauss(2))

fig = Figure(size = (800, 350))
ax1 = Axis(fig[1, 1]; xlabel = "x₁", ylabel = "x₂", title = "Phase portrait")
lines!(ax1, sol.q[:, 1], sol.q[:, 2])

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "state", title = "Time traces")
lines!(ax2, sol.t, sol.q[:, 1]; label = "x₁(t)")
lines!(ax2, sol.t, sol.q[:, 2]; label = "x₂(t)")
axislegend(ax2)

fig
```

## Library functions

```@docs
GeometricProblems.DampedLinearOscillator
```

```@autodocs
Modules = [GeometricProblems.DampedLinearOscillator]
Order   = [:constant, :type, :macro, :function]
```
