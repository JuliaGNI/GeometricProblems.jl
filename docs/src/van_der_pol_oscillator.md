# Van der Pol Oscillator

The **Van der Pol oscillator** is a classic non-conservative, self-excited nonlinear oscillator
introduced by Balthasar van der Pol [vanderpol1926relaxation](@cite) to model
electrical oscillations in triode vacuum-tube circuits, and widely applied to cardiac
pacemaker dynamics, neuronal spiking (FitzHugh–Nagumo), and aeroelastic flutter. Its defining
physical mechanism is **amplitude-dependent nonlinear damping**: energy is pumped into small
oscillations and dissipated at large amplitudes, driving all nonzero trajectories toward a unique
self-sustained periodic limit cycle.

## Equations of Motion

In second-order form, the oscillator satisfies
```math
\ddot{x} - \mu \bigl(1 - x^2\bigr) \dot{x} + x = 0 ,
```
written in the module as the first-order planar ODE on ``(x, y)^\top = (x, \dot{x})^\top``:
```math
\begin{aligned}
    \dot{x} &= y , \\
    \dot{y} &= -x + \mu \bigl(1 - x^2\bigr) y ,
\end{aligned}
```
where ``\mu \ge 0`` is the nonlinear damping parameter (default ``\mu = 2.0``).

The instantaneous rate of change of the mechanical energy ``E = \frac{1}{2}(x^2 + y^2)`` is
```math
\dot{E} = \mu \bigl(1 - x^2\bigr) y^2 .
```
* For ``\mu = 0``, ``\dot{E} = 0`` and the system reduces to the conservative harmonic oscillator.
* For ``\mu > 0``, ``\dot{E} > 0`` when ``|x| < 1`` and ``y \neq 0`` (negative damping injects
  energy, making the origin an unstable source) and ``\dot{E} < 0`` when ``|x| > 1`` and
  ``y \neq 0`` (positive damping removes energy), with ``\dot{E} = 0`` at turning points
  ``y = 0``. The balance between injection and dissipation over a cycle establishes a unique,
  globally attracting limit cycle. For large ``\mu \gg 1``, the dynamics becomes a stiff
  **relaxation oscillation** alternating between slow drifts and rapid transitions.

## Example

Integrating two trajectories starting outside (``q_0 = [3.0, 0.0]``) and inside
(``q_0 = [0.2, 0.0]``) the limit cycle with `Gauss(2)` shows both converging onto the same
attracting periodic orbit:

```@example van_der_pol_oscillator
using GeometricIntegrators: Gauss, integrate
using GeometricProblems.VanDerPolOscillator
using CairoMakie

sol = integrate(odeproblem([3.0, 0.0]), Gauss(2))
sol_inner = integrate(odeproblem([0.2, 0.0]), Gauss(2))

fig = Figure(size = (800, 350))
ax1 = Axis(fig[1, 1]; xlabel = "x", ylabel = "y", title = "Phase portrait")
lines!(ax1, sol.q[:, 1], sol.q[:, 2]; label = "q₀ = [3.0, 0.0]")
lines!(ax1, sol_inner.q[:, 1], sol_inner.q[:, 2]; label = "q₀ = [0.2, 0.0]")
axislegend(ax1; position = :lb)

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "state", title = "Time traces")
lines!(ax2, sol.t, sol.q[:, 1]; label = "x(t)")
lines!(ax2, sol.t, sol.q[:, 2]; label = "y(t)")
axislegend(ax2)

fig
```

## Library Functions

```@docs
GeometricProblems.VanDerPolOscillator
```

```@autodocs
Modules = [GeometricProblems.VanDerPolOscillator]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

vanderpol1926relaxation
```
