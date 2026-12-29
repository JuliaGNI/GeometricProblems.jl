# Cylinder Wake

The mean-field cylinder wake model is a three-dimensional dissipative ODE whose trajectories rise
from the unstable origin near the approximate parabolic slow manifold ``z \approx x^2 + y^2``
(the ``\dot{z} = 0`` nullcline in the fast-relaxation regime ``\lambda \gg \mu``) onto a stable
limit cycle:

```@example cylinder_wake
using GeometricIntegrators: Gauss, integrate
using GeometricProblems.CylinderWake
using CairoMakie

sol = integrate(odeproblem(), Gauss(2))

fig = Figure(size = (850, 380))
ax1 = Axis3(fig[1, 1]; xlabel = "x", ylabel = "y", zlabel = "z", title = "Phase portrait")
lines!(ax1, sol.q[:, 1], sol.q[:, 2], sol.q[:, 3])

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "state", title = "Time traces")
lines!(ax2, sol.t, sol.q[:, 1]; label = "x(t)")
lines!(ax2, sol.t, sol.q[:, 2]; label = "y(t)")
lines!(ax2, sol.t, sol.q[:, 3]; label = "z(t)")
axislegend(ax2; position = :lt)

fig
```

## Library functions

```@docs
GeometricProblems.CylinderWake
```

```@autodocs
Modules = [GeometricProblems.CylinderWake]
Order   = [:constant, :type, :macro, :function]
```
