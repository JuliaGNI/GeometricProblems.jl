@doc raw"""
# Guiding-centre dynamics in an axisymmetric tokamak, in Boozer coordinates

The state is ``q = (\theta, \zeta, \psi, \rho_\parallel) \in \mathbb{R}^4``: the poloidal and the
toroidal angle, the toroidal flux ``\psi > 0`` and the parallel gyroradius ``\rho_\parallel``
(White–Chance form). The equilibrium is analytic, with the field strength
```math
B(\psi, \theta) = B_0 \big( 1 - \varepsilon \sqrt{2 \psi} \cos\theta \big) ,
```
the safety factor ``q_s(\psi) = q_{s0} + q_{s1} \psi``, the poloidal flux
``\psi_p(\psi) = \ln(1 + q_{s1} \psi / q_{s0}) / q_{s1}``, so that ``\psi_p'(\psi) = 1 / q_s(\psi)``, the
toroidal current ``I(\psi) = I_1 \psi`` and the poloidal current ``g(\psi) = g_0``. The degenerate
Lagrangian ``L(q, \dot{q}) = \vartheta(q) \cdot \dot{q} - H(q)`` has the one-form and the
Hamiltonian
```math
\vartheta(q) = \big( \psi + \rho_\parallel I(\psi), \; - \psi_p(\psi) + \rho_\parallel g(\psi), \; 0, \; 0 \big) ,
\qquad
H(q) = \tfrac{1}{2} \rho_\parallel^2 B(\psi, \theta)^2 + \mu B(\psi, \theta) .
```

The one-form is *polarised*: with ``x = (\theta, \zeta)`` and ``y = (\psi, \rho_\parallel)`` it reads
``\vartheta = (\vartheta_x(y), 0)`` with ``\dim x = \dim y = 2``, so the symplectic matrix
``\Omega_{ij} = \partial \vartheta_i / \partial q_j - \partial \vartheta_j / \partial q_i`` has the
block form
```math
\Omega = \begin{pmatrix} 0 & \Theta_y \\ - \Theta_y^T & 0 \end{pmatrix} ,
\qquad
\Theta_y = \frac{\partial \vartheta_x}{\partial y} = \begin{pmatrix}
1 + \rho_\parallel I'(\psi) & I(\psi) \\ - \psi_p'(\psi) + \rho_\parallel g'(\psi) & g(\psi)
\end{pmatrix} ,
```
and ``\det \Omega = (\det \Theta_y)^2`` with
``\det \Theta_y = (1 + \rho_\parallel I') g + I (\psi_p' - \rho_\parallel g')``, which is
``g + \psi_p' I`` where ``I`` and ``g`` are constant. The Euler-Lagrange equations
``\Omega \dot{q} = - \nabla H`` read
``\dot{y} = - \Theta_y^{-1} \nabla_x H`` and ``\dot{x} = \Theta_y^{-T} \nabla_y H``.

The energy ``H`` and the toroidal momentum ``p_\zeta = \vartheta_2`` are exact invariants of the
flow, the latter because ``H`` does not depend on ``\zeta``.

This is the polarised twin of [`GeometricProblems.GuidingCenter4d`](@ref), whose one-form is not
of this form. The problem is available in explicit (`odeproblem`), implicit (`iodeproblem`,
`idaeproblem`, `idaeproblem_spark`) and Lagrangian (`lodeproblem`, `ldaeproblem`) form.
"""
module GuidingCenter4dBoozer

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

# A passing orbit: over t ∈ [0, 100] it makes about 2.2 poloidal and 5.7 toroidal turns, with
# ψ ∈ [1.60, 2.02], so that ε √(2ψ) ≤ 0.21 and B > 0, and det Θ_y ∈ [1.10, 1.13].
const q₀ = [0.3, 0.2, 2.0, 0.5]

function default_parameters(::Type{T} = Float64) where {T}
    (B₀ = T(1.0), ε = T(0.1), qₛ₀ = T(1.5), qₛ₁ = T(0.5),
        I₁ = T(0.1), g₀ = T(1.0), μ = T(0.01))
end

# The loop of the first Poincaré invariant is the ellipse about `q₀` in the plane of the
# coordinates `loop_axes`, with the semi-axes `loop_radii`. The plane of θ and ψ is not
# Lagrangian, Ω₁₃ = 1 + ρ∥ I' ≠ 0 there, so the invariant does not vanish.
const loop_centre = Tuple(q₀)
const loop_axes = (1, 3)
const loop_radii = (0.1, 0.05)

safety_factor(ψ, params) = params.qₛ₀ + params.qₛ₁ * ψ
# ψ_p = ∫ dψ / q_s = ln(1 + x) / qₛ₁ with x = qₛ₁ψ / qₛ₀. Where |x|³ is below the machine epsilon
# of the working precision, the series (ψ / qₛ₀)(1 - x/2 + x²/3), whose relative remainder is
# x³/4, replaces the division by qₛ₁. It covers a constant safety factor, qₛ₁ = 0, and a subnormal
# qₛ₁, where x underflows.
function poloidal_flux(ψ, params)
    x = params.qₛ₁ * ψ / params.qₛ₀
    abs(x)^3 < eps(one(x)) ? ψ / params.qₛ₀ * (1 - x / 2 + x^2 / 3) : log1p(x) / params.qₛ₁
end
toroidal_current(ψ, params) = params.I₁ * ψ
poloidal_current(ψ, params) = params.g₀ + zero(ψ)

"The field strength ``B(\\psi, \\theta)``."
B_norm(q, params) = params.B₀ * (1 - params.ε * sqrt(2q[3]) * cos(q[1]))

_ϑ(t, q, params) = promote(q[3] + q[4] * toroidal_current(q[3], params),
    -poloidal_flux(q[3], params) + q[4] * poloidal_current(q[3], params),
    zero(q[3] * q[4]), zero(q[3] * q[4]))

# The block Θ_y = ∂ϑₓ/∂y, with x = (θ, ζ) and y = (ψ, ρ∥).
function Θy(q, params)
    ψ, ρ = q[3], q[4]
    ((1 + ρ * params.I₁, toroidal_current(ψ, params)),
        (-1 / safety_factor(ψ, params), poloidal_current(ψ, params)))
end

"The determinant ``\\det \\Theta_y``, with ``\\det \\Omega = (\\det \\Theta_y)^2``."
det_Θy(q, params) = (Θ = Θy(q, params); Θ[1][1] * Θ[2][2] - Θ[1][2] * Θ[2][1])

# The rows of the Jacobian `J[i][j] = ∂ϑᵢ/∂qⱼ` of the one-form: only the block ∂ϑₓ/∂y is
# nonzero. Its four entries are promoted to one type, as an integer state with an integer I₁
# makes the first of them an integer.
function _dϑ(t, q, params)
    (a, b), (c, d) = Θy(q, params)
    a, b, c, d = promote(a, b, c, d)
    z = zero(a)
    ((z, z, a, b), (z, z, c, d), (z, z, z, z), (z, z, z, z))
end

hamiltonian(t, q, params) = (Bn = B_norm(q, params); q[4]^2 * Bn^2 / 2 + params.μ * Bn)

function _dH(t, q, params)
    θ, ψ, ρ = q[1], q[3], q[4]
    Bn = B_norm(q, params)
    ∂H∂B = ρ^2 * Bn + params.μ
    ∂B∂θ = params.B₀ * params.ε * sqrt(2ψ) * sin(θ)
    ∂B∂ψ = -params.B₀ * params.ε * cos(θ) / sqrt(2ψ)
    promote(∂H∂B * ∂B∂θ, zero(∂B∂θ), ∂H∂B * ∂B∂ψ, ρ * Bn^2)
end

toroidal_momentum(t, q, params) = _ϑ(t, q, params)[2]

# ẏ = -Θ_y⁻¹ ∇ₓH and ẋ = Θ_y⁻ᵀ ∇_yH.
function _velocity(t, q, params)
    (a, b), (c, d) = Θy(q, params)
    D = a * d - b * c
    ∇H = _dH(t, q, params)
    promote((d * ∇H[3] - c * ∇H[4]) / D,
        (-b * ∇H[3] + a * ∇H[4]) / D,
        -(d * ∇H[1] - b * ∇H[2]) / D,
        -(-c * ∇H[1] + a * ∇H[2]) / D)
end

include("guiding_center_4d_common.jl")

end
