# Damped Cubic Oscillator

The **damped cubic oscillator** is a two-dimensional nonlinear dissipative oscillator with a
purely cubic restoring and damping vector field [brunton2016discovering](@cite). Unlike a linear
oscillator whose frequency and decay rate are amplitude-independent, both the oscillation period
and the damping timescale of the cubic oscillator lengthen algebraically as the amplitude decays
toward the origin, making it a standard benchmark for nonlinear system identification and
structure-preserving or dissipative integrators.

## Equations of Motion

On the state ``(x, y)^\top \in \mathbb{R}^2``, the equations of motion are
```math
\begin{aligned}
    \dot{x} &= \alpha x^3 + \omega y^3 , \\
    \dot{y} &= -\omega x^3 + \alpha y^3 ,
\end{aligned}
```
where ``\alpha`` is the cubic damping coefficient (default ``-0.1``) and ``\omega`` is the cubic
coupling frequency (default ``2.0``).

The system admits the quartic Lyapunov / energy-like function
```math
V(x, y) = \frac{1}{4}\bigl(x^4 + y^4\bigr) ,
```
whose time derivative along trajectories is
```math
\dot{V} = x^3 \dot{x} + y^3 \dot{y} = \alpha \bigl(x^6 + y^6\bigr) .
```
* For ``\alpha = 0``, ``\dot{V} = 0`` and the system is a conservative, non-quadratic Hamiltonian
  oscillator with Hamiltonian ``H = \frac{\omega}{4}(x^4 + y^4)`` whose closed orbits are
  squircle-shaped level sets of ``x^4 + y^4``.
* For ``\alpha < 0``, ``\dot{V} \le 0`` and the phase-space divergence
  ``\nabla \cdot v = 3\alpha(x^2 + y^2) \le 0`` contracts area nonlinearly, causing trajectories
  to decay algebraically (rather than exponentially) into the origin, spiralling inward whenever
  ``\omega \neq 0``.

## Example

Integrating the default problem with `Gauss(2)` shows the characteristic squircle-shaped inward
spiral in phase space and the slowing oscillation frequency as the amplitude decreases:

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

## Library Functions

```@docs
GeometricProblems.DampedCubicOscillator
```

```@autodocs
Modules = [GeometricProblems.DampedCubicOscillator]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

brunton2016discovering
```
