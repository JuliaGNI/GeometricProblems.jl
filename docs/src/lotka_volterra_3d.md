# Lotka-Volterra 3d

The **three-dimensional Lotka–Volterra model** describes three cyclically competing populations
``q = (q_1, q_2, q_3)^\top \in \mathbb{R}_{>0}^3`` (and appears as a finite-dimensional reduction
of the integrable Volterra lattice in plasma physics and nonlinear optics). Because its state
space is odd-dimensional, the Poisson bracket is necessarily **degenerate** and foliates
``\mathbb{R}_{>0}^3`` into two-dimensional symplectic leaves defined by a Casimir invariant.

## Equations of Motion and Geometric Structure

```@docs
GeometricProblems.LotkaVolterra3d
```

Because the skew-symmetric ``3 \times 3`` Poisson matrix ``P(q)`` has rank 2 on the positive
octant, its kernel is spanned by ``\nabla C(q) = (1/q_1, 1/q_2, 1/q_3)^\top``, giving the
**Casimir invariant** `casimir`:
```math
C(q) = \log q_1 + \log q_2 + \log q_3 = \log\bigl(q_1 q_2 q_3\bigr) ,
\qquad P(q) \nabla C(q) = 0 .
```
When ``a_1, a_2, a_3`` all share the same nonzero sign (as in the default
``a_1 = a_2 = a_3 = 1``), ``H`` is strictly convex and coercive in ``\log q`` on each Casimir leaf
``q_1 q_2 q_3 = \text{const}``, so every non-equilibrium trajectory lies on a closed periodic orbit
formed by the intersection of the constant-energy surface ``H(q) = H(q_0)`` and the
constant-Casimir surface ``q_1 q_2 q_3 = \text{const}``.

## Example

Integrating the default problem with `Gauss(2)` traces a closed periodic orbit lying on the
intersection of the constant-energy and constant-Casimir surfaces:

```@example lotka_volterra_3d
using GeometricProblems.LotkaVolterra3d
using GeometricIntegrators: integrate, Gauss
using CairoMakie

sol = integrate(odeproblem(), Gauss(2))
plot_phase_portrait(sol)
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.LotkaVolterra3d]
Order   = [:constant, :type, :macro, :function]
```
