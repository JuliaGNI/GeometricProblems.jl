# Planar Point Vortices

Point vortices are singular concentrations of vorticity in a two-dimensional inviscid,
incompressible fluid (the Helmholtz–Kirchhoff model), where each vortex advects all other
vortices via the Biot–Savart velocity field without self-propulsion. The `PointVortices` module
implements a **nonlinearly deformed** two-vortex variant in which a radially varying background
factor ``S(x, y) = 1 + x^2 + y^2`` enters both the non-canonical symplectic structure and the
logarithmic interaction Hamiltonian, providing a demanding test problem with a **state-dependent**
non-canonical symplectic two-form for variational and projected geometric integrators. (See
[Point Vortices (linear)](point_vortices_linear.md) for the classical flat-plane
Helmholtz–Kirchhoff system with constant bracket.)

## Equations of Motion

For two vortices at positions ``(x_1, y_1)`` and ``(x_2, y_2)`` with fixed circulations
``\gamma_1 = \gamma_2 = 0.5``, stacked as ``q = (x_1, y_1, x_2, y_2)^\top \in \mathbb{R}^4``,
define the radial background factor ``S(x, y) = 1 + x^2 + y^2``. The system is derived from the
degenerate phase-space Lagrangian
```math
L(q, \dot{q}) = \vartheta(q) \cdot \dot{q} - H(q) ,
```
with deformed logarithmic interaction Hamiltonian
```math
H(q) = \frac{\gamma_1 \gamma_2}{2\pi} S(x_1, y_1) \, S(x_2, y_2)
       \log\bigl((x_1 - x_2)^2 + (y_1 - y_2)^2\bigr)
```
and non-canonical one-form
```math
\vartheta(q) = \frac{1}{2} \begin{pmatrix}
    -\gamma_1 y_1 S(x_1, y_1) \\
    +\gamma_1 x_1 S(x_1, y_1) \\
    -\gamma_2 y_2 S(x_2, y_2) \\
    +\gamma_2 x_2 S(x_2, y_2)
\end{pmatrix} .
```

The symplectic two-form (negative exterior derivative ``\Omega = -\mathrm{d}\vartheta``), with
components ``\Omega_{ij}(q) = \partial \vartheta_i / \partial q_j - \partial \vartheta_j / \partial q_i``,
is block-diagonal with state-dependent ``2 \times 2`` blocks
```math
\Omega(q) = \begin{pmatrix}
    0 & -\gamma_1 S_2(x_1, y_1) & 0 & 0 \\
    +\gamma_1 S_2(x_1, y_1) & 0 & 0 & 0 \\
    0 & 0 & 0 & -\gamma_2 S_2(x_2, y_2) \\
    0 & 0 & +\gamma_2 S_2(x_2, y_2) & 0
\end{pmatrix} ,
```
where ``S_2(x, y) = 1 + 2 x^2 + 2 y^2``. The Euler–Lagrange equations
``\Omega(q) \dot{q} = -\nabla H(q)`` yield the non-canonical Hamiltonian flow
```math
\dot{x}_k = -\frac{1}{\gamma_k S_2(x_k, y_k)} \frac{\partial H}{\partial y_k} , \qquad
\dot{y}_k = +\frac{1}{\gamma_k S_2(x_k, y_k)} \frac{\partial H}{\partial x_k}
\qquad (k = 1, 2) .
```
Rotational symmetry of ``S(x, y)`` and ``H(q)`` implies conservation of both the Hamiltonian
``H`` (key `:h`) and the generalised angular momentum (key `:p`),
```math
P(q) = x_1 \vartheta_2 - y_1 \vartheta_1 + x_2 \vartheta_4 - y_2 \vartheta_3
     = \frac{1}{2} \gamma_1 (x_1^2 + y_1^2) S(x_1, y_1)
     + \frac{1}{2} \gamma_2 (x_2^2 + y_2^2) S(x_2, y_2) .
```

## Example

Integrating the default two-vortex problem with `ImplicitMidpoint()` traces the co-rotating
orbits of the two vortices in the plane:

```@example point_vortices
using GeometricProblems.PointVortices
using GeometricIntegrators: integrate, ImplicitMidpoint
using CairoMakie

sol = integrate(odeproblem(), ImplicitMidpoint())

plot_phase_portrait(sol)
```

Both point-vortex modules conserve the energy `:h` and the angular momentum `:p`, so the
generic [diagnostic plots](diagnostics.md) work on their solutions for either invariant.

## Library Functions

```@docs
GeometricProblems.PointVortices
```

```@autodocs
Modules = [GeometricProblems.PointVortices]
Order   = [:constant, :type, :macro, :function]
```
