# Cylinder Wake

The **mean-field cylinder wake model** is a low-dimensional Galerkin reduction of incompressible
two-dimensional fluid flow past a circular cylinder just above the critical Reynolds number for
von Kármán vortex shedding [noack2003hierarchy, brunton2016discovering](@cite). It captures the
essential nonlinear physics of transient vortex-shedding growth and saturation onto a periodic
limit cycle through three modal amplitudes: an oscillating vortex-shedding pair ``(x, y)`` and a
mean-flow shift mode ``z`` representing the Reynolds-stress-induced distortion of the base flow.

## Equations of Motion

On the three-dimensional state ``(x, y, z)^\top \in \mathbb{R}^3``, the governing ODE reads
```math
\begin{aligned}
    \dot{x} &= \mu x - \omega y + A x z , \\
    \dot{y} &= \omega x + \mu y + A y z , \\
    \dot{z} &= -\lambda \bigl(z - x^2 - y^2\bigr) ,
\end{aligned}
```
with linear growth rate ``\mu > 0``, shedding frequency ``\omega``, nonlinear mean-flow feedback
coefficient ``A < 0``, and mean-flow relaxation rate ``\lambda > 0`` (defaults ``\mu = 0.1``,
``\omega = 1.0``, ``A = -0.1``, ``\lambda = 1.0``).

In cylindrical coordinates ``x = r \cos\theta``, ``y = r \sin\theta``, the radial and shift-mode
dynamics decouple from the phase ``\dot{\theta} = \omega`` as
```math
\dot{r} = (\mu + A z) r , \qquad \dot{z} = -\lambda (z - r^2) .
```
Physically, small perturbations near the unstable steady base flow ``(0, 0, 0)`` grow exponentially
at rate ``\mu``, driving the mean-flow shift ``z`` upward along the approximate parabolic slow
manifold ``z \approx x^2 + y^2`` (the ``\dot{z} = 0`` nullcline in the fast-relaxation regime
``\lambda \gg \mu``). Once ``z`` reaches ``z^* = -\mu / A``, the negative feedback ``A z``
neutralises the linear instability and the flow settles onto a stable periodic limit cycle of
radius ``r^* = \sqrt{-\mu / A}`` representing saturated von Kármán vortex shedding.

## Example

Integrating the default problem from a small perturbation near the unstable origin with `Gauss(2)`
traces the transient spiral up the parabolic manifold onto the saturated limit cycle:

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

## Library Functions

```@docs
GeometricProblems.CylinderWake
```

```@autodocs
Modules = [GeometricProblems.CylinderWake]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

noack2003hierarchy
brunton2016discovering
```
