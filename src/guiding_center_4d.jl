@doc raw"""
# Guiding-centre dynamics in an axisymmetric tokamak, in Cartesian coordinates

The state is ``q = (x_1, x_2, x_3, u) \in \mathbb{R}^4``: the guiding-centre position
``x \in \mathbb{R}^3`` and the parallel velocity ``u``. With the cylindrical radius
``R = \sqrt{x_1^2 + x_2^2} > 0`` and the squared minor radius ``r^2 = (R - R_0)^2 + x_3^2``, the
magnetic field of the analytic tokamak equilibrium is
```math
\mathbf{B}(x) = \frac{B_0 R_0}{R^2} \begin{pmatrix} -x_2 \\ x_1 \\ 0 \end{pmatrix}
+ \frac{B_0}{q_s R^2} \begin{pmatrix} -x_1 x_3 \\ -x_2 x_3 \\ R (R - R_0) \end{pmatrix} ,
\qquad
B(x) = |\mathbf{B}(x)| = \frac{B_0}{R} \sqrt{R_0^2 + r^2 / q_s^2} ,
```
with a constant safety factor ``q_s``. Its vector potential,
```math
\mathbf{A}(x) = \frac{B_0 r^2}{2 q_s R^2} \begin{pmatrix} -x_2 \\ x_1 \\ 0 \end{pmatrix}
- B_0 R_0 \ln \frac{R}{R_0} \begin{pmatrix} 0 \\ 0 \\ 1 \end{pmatrix} ,
```
is smooth for ``R > 0`` and satisfies ``\nabla \times \mathbf{A} = \mathbf{B}``. The degenerate
Lagrangian ``L(q, \dot{q}) = \vartheta(q) \cdot \dot{q} - H(q)`` has the one-form and the
Hamiltonian
```math
\vartheta(x, u) = \big( \mathbf{A}(x) + u \, \mathbf{b}(x), \, 0 \big) ,
\qquad
H(x, u) = \tfrac{1}{2} u^2 + \mu B(x) ,
```
with ``\mathbf{b} = \mathbf{B} / B``. The symplectic matrix
``\Omega_{ij} = \partial \vartheta_i / \partial q_j - \partial \vartheta_j / \partial q_i`` holds
``\mathbf{B}^* = \nabla \times (\mathbf{A} + u \mathbf{b})`` in its spatial block and ``\mathbf{b}``
in its last column, and ``\det \Omega = (B^*_\parallel)^2`` with
``B^*_\parallel = \mathbf{b} \cdot \mathbf{B}^*``. The Euler-Lagrange equations
``\Omega(q) \, \dot{q} = - \nabla H(q)`` are the guiding-centre equations
```math
\dot{x} = \frac{u \, \mathbf{B}^* + \mu \, \mathbf{b} \times \nabla B}{B^*_\parallel} ,
\qquad
\dot{u} = - \frac{\mu \, \mathbf{B}^* \cdot \nabla B}{B^*_\parallel} .
```

Only ``\vartheta_4`` vanishes, so this Lagrangian is *not* of the polarised form
``\vartheta = (\vartheta_x(x, y), 0)`` with ``\dim x = \dim y`` that
[`GeometricProblems.GuidingCenter4dBoozer`](@ref) has. The energy ``H`` and the canonical toroidal
momentum ``P_\zeta = x_1 \vartheta_2 - x_2 \vartheta_1`` are exact invariants of the flow.

The problem is available in explicit (`odeproblem`), implicit (`iodeproblem`, `idaeproblem`,
`idaeproblem_spark`) and Lagrangian (`lodeproblem`, `ldaeproblem`) form.
"""
module GuidingCenter4d

using GeometricEquations
using GeometricSolutions

export ϑ, ω, hamiltonian, lagrangian, toroidal_momentum
export odeproblem, iodeproblem, lodeproblem, idaeproblem, idaeproblem_spark, ldaeproblem
export compute_energy_error, compute_momentum_error, compute_toroidal_momentum_error
export poincare_invariant_1st, poincare_invariant_2nd

const Δt = 0.1
const nt = 1000
const DEFAULT_TIMESPAN = (0.0, Δt * nt)
const DEFAULT_TIMESTEP = Δt

# A trapped (banana) orbit: over t ∈ [0, 100] it makes about four bounce periods, with
# R ≥ 1.14, minor radius r ∈ [0.22, 0.58] and B*∥ / B ∈ [0.98, 1.04].
const q₀ = [1.1, 0.47, 0.15, 0.3]

function default_parameters(::Type{T} = Float64) where {T}
    (B₀ = T(20.0), R₀ = T(1.0), qₛ = T(2.0), μ = T(0.05))
end

# The loop of the first Poincaré invariant is the ellipse about `q₀` in the plane of the
# coordinates `loop_axes`, with the semi-axes `loop_radii`. The plane of x₁ and u is not
# Lagrangian, Ω₁₄ = b₁ ≠ 0 there, so the invariant does not vanish.
const loop_centre = Tuple(q₀)
const loop_axes = (1, 4)
const loop_radii = (0.02, 0.02)

# The field and its first derivatives, as tuples: the vector potential `A` and its Jacobian
# `∇A[i][j] = ∂Aᵢ/∂xⱼ`, the field `B` and its Jacobian `∇B`, and the field strength `Bn` and its
# gradient `∇Bn`.
function _field(q, params)
    (; B₀, R₀, qₛ) = params
    x₁, x₂, x₃ = q[1], q[2], q[3]

    R² = x₁^2 + x₂^2
    R = sqrt(R²)
    s = R - R₀
    r² = s^2 + x₃^2
    c = B₀ * R₀
    k = B₀ / qₛ

    ∂R = (x₁ / R, x₂ / R, zero(R))
    ∂r² = (2s * ∂R[1], 2s * ∂R[2], 2x₃)

    # A = a (-x₂, x₁, 0) - c ln(R/R₀) e₃ with a = k r² / 2R²
    a = k * r² / (2R²)
    ∂a = ntuple(j -> k * (∂r²[j] / (2R²) - r² * ∂R[j] / R^3), 3)
    A = (-a * x₂, a * x₁, -c * log(R / R₀))
    ∇A = (ntuple(j -> -x₂ * ∂a[j] - a * (j == 2), 3),
        ntuple(j -> x₁ * ∂a[j] + a * (j == 1), 3),
        ntuple(j -> -c * ∂R[j] / R, 3))

    # B = (N₁ / R², N₂ / R², k (1 - R₀ / R))
    N₁ = -c * x₂ - k * x₁ * x₃
    N₂ = c * x₁ - k * x₂ * x₃
    # promoted, as c does not depend on the state: a Dual state would otherwise mix Dual and
    # Float64 entries, and ∂Nᵢ[j] with the loop index j would box them
    ∂N₁ = promote(-k * x₃, -c, -k * x₁)
    ∂N₂ = promote(c, -k * x₃, -k * x₂)
    B = (N₁ / R², N₂ / R², k * s / R)
    ∇B = (ntuple(j -> ∂N₁[j] / R² - 2N₁ * ∂R[j] / R^3, 3),
        ntuple(j -> ∂N₂[j] / R² - 2N₂ * ∂R[j] / R^3, 3),
        ntuple(j -> k * R₀ * ∂R[j] / R², 3))

    # |B| = B₀ W / R with W = √(R₀² + r² / qₛ²)
    W = sqrt(R₀^2 + r² / qₛ^2)
    Bn = B₀ * W / R
    ∇Bn = ntuple(j -> B₀ * (∂r²[j] / (2qₛ^2 * W * R) - W * ∂R[j] / R²), 3)

    (; A, ∇A, B, ∇B, Bn, ∇Bn)
end

"The vector potential ``\\mathbf{A}(x)`` at the position `q[1:3]`."
A(q, params) = collect(_field(q, params).A)

"The magnetic field ``\\mathbf{B}(x)`` at the position `q[1:3]`."
B(q, params) = collect(_field(q, params).B)

"The magnetic field strength ``B(x) = |\\mathbf{B}(x)|`` at the position `q[1:3]`."
B_norm(q, params) = _field(q, params).Bn

"The unit vector ``\\mathbf{b}(x) = \\mathbf{B}(x) / B(x)`` at the position `q[1:3]`."
b(q, params) = B(q, params) ./ B_norm(q, params)

function _ϑ(t, q, params)
    F = _field(q, params)
    u = q[4]
    promote(F.A[1] + u * F.B[1] / F.Bn, F.A[2] + u * F.B[2] / F.Bn,
        F.A[3] + u * F.B[3] / F.Bn, zero(u * F.Bn))
end

# The rows of the Jacobian `J[i][j] = ∂ϑᵢ/∂qⱼ` of the one-form. With b = B / |B|,
# ∂bᵢ/∂xⱼ = ∂Bᵢ/∂xⱼ / |B| - Bᵢ ∂|B|/∂xⱼ / |B|², and ∂ϑᵢ/∂u = bᵢ.
function _dϑ(t, q, params)
    F = _field(q, params)
    u = q[4]
    row(i) = (
        ntuple(j -> F.∇A[i][j] + u * (F.∇B[i][j] / F.Bn - F.B[i] * F.∇Bn[j] / F.Bn^2), 3)...,
        F.B[i] / F.Bn)
    J = promote(row(1)..., row(2)..., row(3)..., zero(u * F.Bn))
    z = J[13]
    (ntuple(j -> J[j], 4), ntuple(j -> J[4 + j], 4), ntuple(j -> J[8 + j], 4), (z, z, z, z))
end

hamiltonian(t, q, params) = q[4]^2 / 2 + params.μ * _field(q, params).Bn

function _dH(t, q, params)
    F = _field(q, params)
    promote(params.μ * F.∇Bn[1], params.μ * F.∇Bn[2], params.μ * F.∇Bn[3], q[4])
end

toroidal_momentum(t, q, params) = (Θ = _ϑ(t, q, params); q[1] * Θ[2] - q[2] * Θ[1])

# B* = ∇ × (A + u b), read off the spatial block of Ω = J - Jᵀ: Ω₂₃ = -B*₁, Ω₁₃ = B*₂, Ω₁₂ = -B*₃.
function _B_star(t, q, params)
    J = _dϑ(t, q, params)
    (J[3][2] - J[2][3], J[1][3] - J[3][1], J[2][1] - J[1][2])
end

B_star(t, q, params) = [_B_star(t, q, params)...]

"The parallel component ``B^*_\\parallel = \\mathbf{b} \\cdot \\mathbf{B}^*``, with ``\\det \\Omega = (B^*_\\parallel)^2``."
B_star_parallel(t, q, params) = sum(b(q, params) .* B_star(t, q, params))

# The guiding-centre velocity (ẋ, u̇) = ((u B* + μ b × ∇B) / B*∥, -μ B* ⋅ ∇B / B*∥).
function _velocity(t, q, params)
    F = _field(q, params)
    μ = params.μ
    u = q[4]
    Bs = _B_star(t, q, params)
    bv = F.B ./ F.Bn
    Bpar = sum(bv .* Bs)
    drift = (bv[2] * F.∇Bn[3] - bv[3] * F.∇Bn[2],
        bv[3] * F.∇Bn[1] - bv[1] * F.∇Bn[3],
        bv[1] * F.∇Bn[2] - bv[2] * F.∇Bn[1])
    promote((u * Bs[1] + μ * drift[1]) / Bpar,
        (u * Bs[2] + μ * drift[2]) / Bpar,
        (u * Bs[3] + μ * drift[3]) / Bpar,
        -μ * sum(Bs .* F.∇Bn) / Bpar)
end

include("guiding_center_4d_common.jl")

end
