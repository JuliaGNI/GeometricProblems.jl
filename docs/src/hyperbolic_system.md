# Hyperbolic System

The **two-dimensional hyperbolic system** is a canonical slow–fast nonlinear model with an exact
curved **invariant slow manifold** [brunton2016discovering](@cite). It models multi-scale
dissipative physics—such as fast chemical equilibration, rapid thermal relaxation, or boundary-layer
dynamics—where fast degrees of freedom quickly collapse onto a low-dimensional attracting manifold
parameterised by the slow variables, and the subsequent evolution proceeds slowly along that
manifold toward equilibrium.

## Equations of Motion

On the state ``(x, y)^\top \in \mathbb{R}^2``, the coupled ODE system reads
```math
\begin{aligned}
    \dot{x} &= \mu x , \\
    \dot{y} &= \lambda \bigl(y - x^2\bigr) ,
\end{aligned}
```
where ``\mu < 0`` is the slow decay rate (default ``-0.05``) and ``\lambda < 0`` is the fast
relaxation rate (default ``-1.0``), with ``|\lambda| \gg |\mu|``.

Because the equation for ``x`` is linear and decoupled, the system can be solved analytically
(implemented in [`GeometricProblems.HyperbolicSystem.exact_solution`](@ref)). For
``\lambda \neq 2\mu``, the solution from ``(x_0, y_0)`` at ``t_0`` is
```math
x(t) = x_0 e^{\mu(t - t_0)} , \qquad
y(t) = \left(y_0 - \frac{\lambda}{\lambda - 2\mu} x_0^2\right) e^{\lambda(t - t_0)}
     + \frac{\lambda}{\lambda - 2\mu} x_0^2 e^{2\mu(t - t_0)} .
```
The first term decays rapidly at rate ``\lambda``, leaving trajectories on the exact parabolic
invariant slow manifold
```math
y = \frac{\lambda}{\lambda - 2\mu} x^2 ,
```
which approaches the ``y``-nullcline ``y = x^2`` in the singular-perturbation limit
``|\lambda| \gg |\mu|``. In the resonant case ``\lambda = 2\mu``, the second component takes the
secular form ``y(t) = (y_0 - \lambda x_0^2 (t - t_0)) e^{\lambda(t - t_0)}``.

## Example

Integrating the default problem with `Gauss(2)` shows the rapid initial collapse from
``(x_0, y_0) = (1, 2)`` onto the exact parabolic slow manifold, followed by slow decay toward the
origin:

```@example hyperbolic_system
using GeometricIntegrators: Gauss, integrate
using GeometricProblems.HyperbolicSystem
using CairoMakie

params = default_parameters()
sol = integrate(odeproblem(; parameters = params), Gauss(2))
xs = range(0.0, 1.05; length = 200)
c = params.λ / (params.λ - 2 * params.μ)

fig = Figure(size = (800, 350))
ax1 = Axis(fig[1, 1]; xlabel = "x", ylabel = "y", title = "Phase portrait")
lines!(ax1, xs, c .* xs .^ 2; linestyle = :dash, label = "y = (λ / (λ - 2μ)) x²")
lines!(ax1, sol.q[:, 1], sol.q[:, 2]; label = "trajectory")
axislegend(ax1; position = :lt)

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "state", title = "Time traces")
lines!(ax2, sol.t, sol.q[:, 1]; label = "x(t)")
lines!(ax2, sol.t, sol.q[:, 2]; label = "y(t)")
axislegend(ax2)

fig
```

## Library Functions

```@docs
GeometricProblems.HyperbolicSystem
```

```@autodocs
Modules = [GeometricProblems.HyperbolicSystem]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

brunton2016discovering
```
