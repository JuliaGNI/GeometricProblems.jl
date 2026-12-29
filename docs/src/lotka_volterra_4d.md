# Lotka-Volterra 4d

The **four-dimensional Lotka–Volterra system** models four interacting biological populations
``q = (q_1, q_2, q_3, q_4)^\top \in \mathbb{R}_{>0}^4`` coupled through antisymmetric
predator–prey interactions. Beyond population biology, it is a standard high-dimensional test
problem for **non-canonical Hamiltonian** and **degenerate variational** integrators, because its
phase-space Lagrangian is linear in the velocities and admits multiple gauge-equivalent one-forms
that yield distinct variational schemes for the same continuous dynamics.

## Equations of Motion

The system is governed by the non-canonical Hamiltonian
```math
H(q) = \sum_{i=1}^{4} \bigl(a_i q_i + b_i \log q_i\bigr) ,
```
together with the skew-symmetric Poisson structure ``P_{ij}(q) = s_{ij} q_i q_j`` (where
``s_{ij} = +1`` for ``i < j``, ``-1`` for ``i > j``, and ``0`` for ``i = j``), yielding
``\dot{q} = P(q) \nabla H(q)``:
```math
\begin{aligned}
    \dot{q}_1 &= q_1 \bigl(\hphantom{-} a_2 q_2 + a_3 q_3 + a_4 q_4 + b_2 + b_3 + b_4\bigr) , \\
    \dot{q}_2 &= q_2 \bigl(- a_1 q_1 + a_3 q_3 + a_4 q_4 - b_1 + b_3 + b_4\bigr) , \\
    \dot{q}_3 &= q_3 \bigl(- a_1 q_1 - a_2 q_2 + a_4 q_4 - b_1 - b_2 + b_4\bigr) , \\
    \dot{q}_4 &= q_4 \bigl(- a_1 q_1 - a_2 q_2 - a_3 q_3 - b_1 - b_2 - b_3\bigr) .
\end{aligned}
```
Here ``a_i`` and ``b_i`` control the inter-species interaction weights and intrinsic growth/decay
rates (defaults ``a = (1, 1, 1, 1)``, ``b = (-1, -2, -1, -1)``).

Equivalently, the equations arise as the Euler–Lagrange equations ``\Omega(q) \dot{q} = -\nabla H(q)``
of the **degenerate (phase-space) Lagrangian**
```math
L(q, \dot{q}) = \vartheta(q) \cdot \dot{q} - H(q) ,
```
with one-form components
```math
\begin{aligned}
    \vartheta_1(q) &= \frac{+\log q_2 - \log q_3 + \log q_4}{2 q_1} , &
    \vartheta_2(q) &= \frac{-\log q_1 + \log q_3 - \log q_4}{2 q_2} , \\
    \vartheta_3(q) &= \frac{+\log q_1 - \log q_2 + \log q_4}{2 q_3} , &
    \vartheta_4(q) &= \frac{-\log q_1 + \log q_2 - \log q_3}{2 q_4} ,
\end{aligned}
```
and non-canonical symplectic two-form
``\Omega_{ij}(q) = \partial \vartheta_i / \partial q_j - \partial \vartheta_j / \partial q_i``,
which satisfies ``\Omega(q) = -P(q)^{-1}``. Because the Lagrangian is linear in ``\dot{q}``, the
conjugate momenta satisfy the primary constraint ``p = \vartheta(q)``, giving rise to the
implicit (`iodeproblem`, `lodeproblem`) and differential-algebraic (`pdaeproblem`, `idaeproblem`,
`ldaeproblem`) formulations.

A symbolically generated Lagrangian family with configurable matrices ``A`` and ``B``,
```math
L(q, \dot{q}) = \frac{1}{2} (\log q)^\top A \frac{\dot{q}}{q} + q^\top B \dot{q} - H(q) ,
```
is also provided by [`GeometricProblems.LotkaVolterra4dLagrangian`](@ref).

## Example

Integrating the default problem with `Gauss(2)` traces a quasi-periodic trajectory on the
constant-energy manifold; below is its projection onto the ``(q_1, q_2)`` plane:

```@example lotka_volterra_4d
using GeometricProblems.LotkaVolterra4d
using GeometricIntegrators: integrate, Gauss
using CairoMakie

sol = integrate(odeproblem(), Gauss(2))
plot_phase_portrait(sol)
```

## Library Functions

```@docs
GeometricProblems.LotkaVolterra4d
```

```@autodocs
Modules = [GeometricProblems.LotkaVolterra4d]
Order   = [:constant, :type, :macro, :function]
```

### Symbolic Lagrangian Variant

```@docs
GeometricProblems.LotkaVolterra4dLagrangian
```

```@autodocs
Modules = [GeometricProblems.LotkaVolterra4dLagrangian]
Order   = [:constant, :type, :macro, :function]
```
