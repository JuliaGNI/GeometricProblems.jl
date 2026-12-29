@doc raw"""
# Heavy Top

Heavy rigid body with one fixed point moving in a uniform gravitational field, formulated as
Euler–Poisson equations on the Lie–Poisson manifold ``\mathfrak{se}(3)^* \cong \mathbb{R}^6``
[marsden1999introduction](@cite).

In body-frame variables ``z = (\Pi, \Gamma)^\top \in \mathbb{R}^3 \times \mathbb{R}^3``, where
``\Pi`` is the angular momentum and ``\Gamma`` is the unit vector pointing vertically upward along
the gravity axis, the equations of motion are
```math
\begin{aligned}
    \dot{\Pi} &= \Pi \times \Omega + m g \, \Gamma \times \chi , \\
    \dot{\Gamma} &= \Gamma \times \Omega ,
\end{aligned}
```
with angular velocity ``\Omega = (\Pi_1 / I_1, \Pi_2 / I_2, \Pi_3 / I_3)^\top``, principal
moments of inertia ``I_1, I_2, I_3 > 0``, mass ``m > 0``, gravitational acceleration ``g``, and
pivot-to-center-of-mass vector ``\chi = (\chi_1, \chi_2, \chi_3)^\top`` in body coordinates.

Equivalently, ``\dot{z} = P(z) \nabla H(z)`` with Hamiltonian
```math
H(\Pi, \Gamma) = \frac{1}{2} \left(
    \frac{\Pi_1^2}{I_1} + \frac{\Pi_2^2}{I_2} + \frac{\Pi_3^2}{I_3}
\right) + m g \, \chi \cdot \Gamma
```
and state-dependent skew-symmetric ``\mathfrak{se}(3)^*`` Lie–Poisson operator
```math
P(\Pi, \Gamma) = \begin{pmatrix}
    \hat{\Pi} & \hat{\Gamma} \\
    \hat{\Gamma} & 0
\end{pmatrix} , \qquad
P(\Pi, \Gamma) \begin{pmatrix} a \\ b \end{pmatrix}
= \begin{pmatrix} \Pi \times a + \Gamma \times b \\ \Gamma \times a \end{pmatrix} .
```
The bracket has two independent Casimir invariants annihilated identically by ``P(z)``:
```math
C_1(\Pi, \Gamma) = \frac{1}{2} \|\Gamma\|^2 , \qquad
C_2(\Pi, \Gamma) = \Pi \cdot \Gamma .
```
"""
module HeavyTop

using GeometricEquations: ODEEnsemble, ODEProblem, PoissonODEProblem
using Parameters: @unpack

export odeproblem, odeensemble, poissonodeproblem
export hamiltonian, casimir_norm, casimir_dot, ∇H!, poisson_action!
export default_parameters

const DEFAULT_TIMESPAN = (0.0, 50.0)
const DEFAULT_TIMESTEP = 0.05

"""
    default_parameters(::Type{T} = Float64)

Default parameters `(I₁, I₂, I₃, m, g, χ₁, χ₂, χ₃)` for the heavy top with element type `T`.
"""
default_parameters(::Type{T} = Float64) where {T} = (
    I₁ = T(2.0),
    I₂ = T(1.0),
    I₃ = T(2.0 / 3.0),
    m = T(1.0),
    g = T(1.0),
    χ₁ = T(0.0),
    χ₂ = T(0.0),
    χ₃ = T(1.0)
)

const q₀ = [0.0, 0.5, 2.0, sin(0.5), 0.0, cos(0.5)]
const q₁ = [0.3, 0.2, 2.2, sin(0.8), 0.0, cos(0.8)]
const q₂ = [-0.2, 0.6, 1.8, sin(1.1), 0.0, cos(1.1)]

@noinline function _throw_length_mismatch(fname::AbstractString, got::Int, expected::Int)
    throw(ArgumentError("$fname requires a vector of length $expected, got $got"))
end

@inline function _check_length(x, expected::Int, fname::AbstractString)
    length(x) == expected || _throw_length_mismatch(fname, length(x), expected)
    nothing
end

function _validate_parameters(params)
    @unpack I₁, I₂, I₃, m, g, χ₁, χ₂, χ₃ = params
    (isfinite(I₁) && I₁ > 0) ||
        throw(ArgumentError("principal moment of inertia I₁ must be finite and positive, got $I₁"))
    (isfinite(I₂) && I₂ > 0) ||
        throw(ArgumentError("principal moment of inertia I₂ must be finite and positive, got $I₂"))
    (isfinite(I₃) && I₃ > 0) ||
        throw(ArgumentError("principal moment of inertia I₃ must be finite and positive, got $I₃"))
    (isfinite(m) && m > 0) ||
        throw(ArgumentError("mass m must be finite and positive, got $m"))
    isfinite(g) ||
        throw(ArgumentError("gravitational acceleration g must be finite, got $g"))
    (isfinite(χ₁) && isfinite(χ₂) && isfinite(χ₃)) ||
        throw(ArgumentError("center-of-mass coordinates (χ₁, χ₂, χ₃) must be finite"))
    nothing
end

function _validate_ensemble_samples(samples)
    if samples isa AbstractVector{<:Number}
        length(samples) == 6 ||
            throw(ArgumentError("odeensemble requires length-6 state vectors in samples, got length $(length(samples))"))
    else
        (!isempty(samples) && all(s -> length(s) == 6, samples)) ||
            throw(ArgumentError("odeensemble requires length-6 state vectors in samples"))
    end
    nothing
end

function _validate_ensemble_parameters(parameters)
    if parameters isa AbstractVector
        isempty(parameters) &&
            throw(ArgumentError("odeensemble requires at least one parameter set"))
        foreach(_validate_parameters, parameters)
    else
        _validate_parameters(parameters)
    end
    nothing
end

@doc raw"""
    hamiltonian(t, z, params)

Total energy
``H(\Pi, \Gamma) = \frac{1}{2}(\Pi_1^2 / I_1 + \Pi_2^2 / I_2 + \Pi_3^2 / I_3) + m g (\chi \cdot \Gamma)``
of the heavy top.
"""
function hamiltonian(t, z, params)
    _check_length(z, 6, "hamiltonian")
    @unpack I₁, I₂, I₃, m, g, χ₁, χ₂, χ₃ = params
    @inbounds begin
        Π₁, Π₂, Π₃ = z[1], z[2], z[3]
        Γ₁, Γ₂, Γ₃ = z[4], z[5], z[6]
        return (Π₁^2 / I₁ + Π₂^2 / I₂ + Π₃^2 / I₃) / 2 +
               m * g * (χ₁ * Γ₁ + χ₂ * Γ₂ + χ₃ * Γ₃)
    end
end

@doc raw"""
    casimir_norm(t, z, params)

First Casimir invariant ``C_1(\Pi, \Gamma) = \frac{1}{2} \|\Gamma\|^2`` of the
``\mathfrak{se}(3)^*`` Lie–Poisson bracket.
"""
function casimir_norm(t, z, params)
    _check_length(z, 6, "casimir_norm")
    @inbounds (z[4]^2 + z[5]^2 + z[6]^2) / 2
end

@doc raw"""
    casimir_dot(t, z, params)

Second Casimir invariant ``C_2(\Pi, \Gamma) = \Pi \cdot \Gamma`` (vertical component of angular
momentum) of the ``\mathfrak{se}(3)^*`` Lie–Poisson bracket.
"""
function casimir_dot(t, z, params)
    _check_length(z, 6, "casimir_dot")
    @inbounds z[1] * z[4] + z[2] * z[5] + z[3] * z[6]
end

@doc raw"""
    ∇H!(grad, t, z, params)

In-place gradient of the heavy-top Hamiltonian,
``\nabla H(\Pi, \Gamma) = (\Pi_1 / I_1, \Pi_2 / I_2, \Pi_3 / I_3, m g \chi_1, m g \chi_2, m g \chi_3)^\top``.
Zero allocations and aliasing-safe.
"""
function ∇H!(grad, t, z, params)
    _check_length(grad, 6, "∇H!")
    _check_length(z, 6, "∇H!")
    @unpack I₁, I₂, I₃, m, g, χ₁, χ₂, χ₃ = params
    mg = m * g
    @inbounds begin
        Π₁, Π₂, Π₃ = z[1], z[2], z[3]
        grad[1] = Π₁ / I₁
        grad[2] = Π₂ / I₂
        grad[3] = Π₃ / I₃
        grad[4] = mg * χ₁
        grad[5] = mg * χ₂
        grad[6] = mg * χ₃
    end
    nothing
end

@doc raw"""
    poisson_action!(out, t, z, grad, params)

Compute the ``\mathfrak{se}(3)^*`` Lie–Poisson bracket action
``\text{out} = P(\Pi, \Gamma) \begin{pmatrix} a \\ b \end{pmatrix} = \begin{pmatrix} \Pi \times a + \Gamma \times b \\ \Gamma \times a \end{pmatrix}``
in place with zero allocations. Aliasing-safe.
"""
function poisson_action!(out, t, z, grad, params)
    _check_length(out, 6, "poisson_action!")
    _check_length(z, 6, "poisson_action!")
    _check_length(grad, 6, "poisson_action!")
    @inbounds begin
        Π₁, Π₂, Π₃ = z[1], z[2], z[3]
        Γ₁, Γ₂, Γ₃ = z[4], z[5], z[6]
        a₁, a₂, a₃ = grad[1], grad[2], grad[3]
        b₁, b₂, b₃ = grad[4], grad[5], grad[6]
        out[1] = (Π₂ * a₃ - Π₃ * a₂) + (Γ₂ * b₃ - Γ₃ * b₂)
        out[2] = (Π₃ * a₁ - Π₁ * a₃) + (Γ₃ * b₁ - Γ₁ * b₃)
        out[3] = (Π₁ * a₂ - Π₂ * a₁) + (Γ₁ * b₂ - Γ₂ * b₁)
        out[4] = Γ₂ * a₃ - Γ₃ * a₂
        out[5] = Γ₃ * a₁ - Γ₁ * a₃
        out[6] = Γ₁ * a₂ - Γ₂ * a₁
    end
    nothing
end

function heavy_top_v(v, t, z, params)
    _check_length(v, 6, "heavy_top_v")
    _check_length(z, 6, "heavy_top_v")
    @unpack I₁, I₂, I₃, m, g, χ₁, χ₂, χ₃ = params
    mg = m * g
    @inbounds begin
        Π₁, Π₂, Π₃ = z[1], z[2], z[3]
        Γ₁, Γ₂, Γ₃ = z[4], z[5], z[6]
        Ω₁ = Π₁ / I₁
        Ω₂ = Π₂ / I₂
        Ω₃ = Π₃ / I₃
        v[1] = (Π₂ * Ω₃ - Π₃ * Ω₂) + mg * (Γ₂ * χ₃ - Γ₃ * χ₂)
        v[2] = (Π₃ * Ω₁ - Π₁ * Ω₃) + mg * (Γ₃ * χ₁ - Γ₁ * χ₃)
        v[3] = (Π₁ * Ω₂ - Π₂ * Ω₁) + mg * (Γ₁ * χ₂ - Γ₂ * χ₁)
        v[4] = Γ₂ * Ω₃ - Γ₃ * Ω₂
        v[5] = Γ₃ * Ω₁ - Γ₁ * Ω₃
        v[6] = Γ₁ * Ω₂ - Γ₂ * Ω₁
    end
    nothing
end

const INVARIANTS = (h = hamiltonian, c₁ = casimir_norm, c₂ = casimir_dot)

"""
    odeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

First-order Euler–Poisson ODE problem (`ODEProblem`) for the heavy top on
``z = (\\Pi, \\Gamma) \\in \\mathbb{R}^6`` with conserved invariants `h`, `c₁`, and `c₂`.
"""
function odeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    length(q₀) == 6 ||
        throw(ArgumentError("odeproblem requires a length-6 state vector q₀, got length $(length(q₀))"))
    _validate_parameters(parameters)
    ODEProblem(heavy_top_v, timespan, timestep, q₀;
        invariants = INVARIANTS, parameters = parameters)
end

"""
    odeensemble(samples = [q₀, q₁, q₂]; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

ODE ensemble (`ODEEnsemble`) for the heavy top with varying initial conditions and/or parameters.
"""
function odeensemble(samples = [q₀, q₁, q₂]; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    _validate_ensemble_samples(samples)
    _validate_ensemble_parameters(parameters)
    ODEEnsemble(heavy_top_v, timespan, timestep, samples;
        invariants = INVARIANTS, parameters = parameters)
end

@doc raw"""
    poissonodeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Lie–Poisson ODE problem (`PoissonODEProblem`) for the heavy top on ``\mathfrak{se}(3)^*`` with
state-dependent bracket [`poisson_action!`](@ref), Hamiltonian [`hamiltonian`](@ref), gradient
[`∇H!`](@ref), and conserved invariants `h` (energy), `c₁` (``\frac{1}{2}\|\Gamma\|^2``), and
`c₂` (``\Pi \cdot \Gamma``).
"""
function poissonodeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    length(q₀) == 6 ||
        throw(ArgumentError("poissonodeproblem requires a length-6 state vector q₀, got length $(length(q₀))"))
    _validate_parameters(parameters)
    PoissonODEProblem(poisson_action!, hamiltonian, timespan, timestep, q₀;
        ∇H = ∇H!, v = heavy_top_v, constant_bracket = false,
        invariants = INVARIANTS, parameters = parameters)
end

end
