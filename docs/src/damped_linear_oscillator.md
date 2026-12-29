# Damped Linear Oscillator

The **damped linear oscillator** is a two-dimensional linear dissipative system representing a
linearly damped harmonic mode—such as an RLC electrical circuit, a viscously damped mechanical
oscillator in normal-form coordinates, or a single decaying eigenmode of a linearised PDE
[brunton2016discovering](@cite). Because its exact solution is known in closed form, it provides
a clean reference benchmark for verifying numerical convergence and dissipation accuracy.

## Equations of Motion

On the state ``(x_1, x_2)^\top \in \mathbb{R}^2``, the linear ODE reads
```math
\begin{aligned}
    \dot{x}_1 &= \alpha x_1 + \omega x_2 , \\
    \dot{x}_2 &= -\omega x_1 + \alpha x_2 ,
\end{aligned}
```
where ``\alpha`` is the linear damping rate (default ``-0.1``) and ``\omega`` is the angular
oscillation frequency (default ``2.0``).

The system matrix has complex conjugate eigenvalues ``\alpha \pm i \omega`` and constant
phase-space divergence ``\nabla \cdot v = 2\alpha``. Consequently, phase-space area contracts
exponentially as ``e^{2\alpha t}`` for ``\alpha < 0``, and the squared radius
``r^2 = x_1^2 + x_2^2`` satisfies ``\frac{\mathrm{d}}{\mathrm{d}t}(r^2) = 2\alpha r^2``. In the
undamped limit ``\alpha = 0`` the flow reduces to a conservative rotation (harmonic oscillator).

From initial condition ``(x_{1,0}, x_{2,0})`` at time ``t_0``, the closed-form solution (provided
by [`GeometricProblems.DampedLinearOscillator.exact_solution`](@ref)) is
```math
\begin{aligned}
    x_1(t) &= e^{\alpha (t - t_0)} \bigl(x_{1,0} \cos(\omega (t - t_0)) + x_{2,0} \sin(\omega (t - t_0))\bigr) , \\
    x_2(t) &= e^{\alpha (t - t_0)} \bigl(-x_{1,0} \sin(\omega (t - t_0)) + x_{2,0} \cos(\omega (t - t_0))\bigr) .
\end{aligned}
```

## Example

Integrating the default problem with `Gauss(2)` traces an exponentially decaying spiral toward
the origin:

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

## Library Functions

```@docs
GeometricProblems.DampedLinearOscillator
```

```@autodocs
Modules = [GeometricProblems.DampedLinearOscillator]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

brunton2016discovering
```
