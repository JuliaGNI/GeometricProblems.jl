# Lotka-Volterra 2d

The **two-dimensional Lotka–Volterra model** describes the nonlinear population dynamics of two
interacting biological species—prey ``q_1 > 0`` and predator ``q_2 > 0``—in mathematical ecology,
and arises equally in chemical kinetics and plasma wave–wave interaction models. In the absence of
predators the prey grows exponentially, while in the absence of prey the predator decays
exponentially; bilinear predation couples the two into closed, periodic population cycles around
a non-trivial coexistence equilibrium.

## Equations of Motion

The two-species equations read
```math
\begin{aligned}
    \dot{q}_1 &= \hphantom{-} q_1 \bigl(a_2 q_2 + b_2\bigr) , \\
    \dot{q}_2 &= -q_2 \bigl(a_1 q_1 + b_1\bigr) ,
\end{aligned}
```
which form a **non-canonical Hamiltonian (Poisson) system** on the positive quadrant
``\mathbb{R}_{>0}^2``:
```math
\dot{q} = \begin{pmatrix}
    0 & +q_1 q_2 \\
    -q_1 q_2 & 0
\end{pmatrix} \nabla H(q) , \qquad
H(q) = a_1 q_1 + a_2 q_2 + b_1 \log q_1 + b_2 \log q_2 .
```
For ``a_1, a_2 < 0`` and ``b_1, b_2 > 0`` (defaults ``a_1 = a_2 = -1``, ``b_1 = 1``, ``b_2 = 2``),
the coexistence equilibrium lies at ``q^* = (-b_1 / a_1, \, -b_2 / a_2)``. Every non-equilibrium
solution in the positive quadrant stays on a closed level curve of the conserved Hamiltonian
``H(q)`` encircling ``q^*``, and preserves the weighted symplectic two-form
``\omega = (q_1 q_2)^{-1}\,\mathrm{d}q_1 \wedge \mathrm{d}q_2``.

## Example

Integrating the default problem with `Gauss(1)` (`ImplicitMidpoint`) traces a closed periodic
predator–prey cycle in the ``(q_1, q_2)`` plane:

```@example lotka_volterra_2d
using GeometricIntegrators
using GeometricProblems.LotkaVolterra2d
using CairoMakie

ode = odeproblem()
sol = integrate(ode, Gauss(1))

plot_phase_portrait(sol)
```

## Sub-models

The Euler–Lagrange equations of the Lotka–Volterra model can be obtained from different degenerate
phase-space Lagrangians ``L(q, \dot{q}) = \vartheta(q) \cdot \dot{q} - H(q)``, which are connected
by gauge transformations ``\vartheta \mapsto \vartheta + \nabla \chi``. Although all four produce
the same continuous equations of motion, they lead to different variational integrators.
Therefore four sub-models based on distinct one-forms are implemented:

```@docs
GeometricProblems.LotkaVolterra2d
```

```@docs
GeometricProblems.LotkaVolterra2dSymmetric
```

```@docs
GeometricProblems.LotkaVolterra2dSingular
```

```@docs
GeometricProblems.LotkaVolterra2dGauge
```

## User Functions

The plotting functions (`plot_solution`, `plot_phase_portrait`, `plot_traces`) are provided by the
`LotkaVolterra2dPlots` extension and become available once a Makie backend such as `CairoMakie` is
loaded.

```@autodocs
Modules = [GeometricProblems.LotkaVolterra2d]
Order   = [:constant, :type, :macro, :function]
```

## Poincaré Invariants

The Poincaré invariants are provided by the `LotkaVolterra2dPoincareInvariants` extension and
become available once `PoincareInvariants` is loaded. Each of the four sub-models carries its own
pair, built over its own one- and two-form. The pair belonging to `LotkaVolterra2d` is listed
under User Functions above.

```@docs
GeometricProblems.LotkaVolterra2dSymmetric.poincare_invariant_1st
GeometricProblems.LotkaVolterra2dSymmetric.poincare_invariant_2nd
GeometricProblems.LotkaVolterra2dSingular.poincare_invariant_1st
GeometricProblems.LotkaVolterra2dSingular.poincare_invariant_2nd
GeometricProblems.LotkaVolterra2dGauge.poincare_invariant_1st
GeometricProblems.LotkaVolterra2dGauge.poincare_invariant_2nd
```
