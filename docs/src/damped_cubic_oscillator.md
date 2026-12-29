# Damped Cubic Oscillator

The damped cubic oscillator is a two-dimensional nonlinear dissipative system with a purely cubic
vector field:

```@example damped_cubic_oscillator
using GeometricIntegrators: Gauss, integrate
using GeometricProblems.DampedCubicOscillator
using CairoMakie

sol = integrate(odeproblem(), Gauss(2))

fig = Figure(size = (800, 350))
ax1 = Axis(fig[1, 1]; xlabel = "x", ylabel = "y", title = "Phase portrait")
lines!(ax1, sol.q[:, 1], sol.q[:, 2])

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "state", title = "Time traces")
lines!(ax2, sol.t, sol.q[:, 1]; label = "x(t)")
lines!(ax2, sol.t, sol.q[:, 2]; label = "y(t)")
axislegend(ax2)

fig
```

## Library functions

```@docs
GeometricProblems.DampedCubicOscillator
```

```@autodocs
Modules = [GeometricProblems.DampedCubicOscillator]
Order   = [:constant, :type, :macro, :function]
```
