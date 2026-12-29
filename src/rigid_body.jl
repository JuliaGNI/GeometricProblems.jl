@doc raw"""
# Rigid body

Free rigid body (Euler's equations) for angular momentum ``q = (x, y, z)^\top \in \mathbb{R}^3``:
```math
\begin{aligned}
    \dot{x} &= A y z , \\
    \dot{y} &= B x z , \\
    \dot{z} &= C x y ,
\end{aligned}
```
where ``A = (I_2 - I_3)/(I_2 I_3)``, ``B = (I_3 - I_1)/(I_3 I_1)``, and
``C = (I_1 - I_2)/(I_1 I_2)``; ``I_1, I_2, I_3 > 0`` are the *principal moments of inertia*.

Equivalently, the system is a Lie–Poisson ODE ``\dot{q} = P(q) \nabla H(q)`` on
``\mathfrak{so}(3)^* \cong \mathbb{R}^3`` with Hamiltonian
```math
H(q) = \frac{1}{2} \left( \frac{q_1^2}{I_1} + \frac{q_2^2}{I_2} + \frac{q_3^2}{I_3} \right) ,
```
Casimir invariant
```math
C(q) = \frac{1}{2} \left( q_1^2 + q_2^2 + q_3^2 \right) ,
```
and state-dependent skew-symmetric Poisson matrix
```math
P(q) = \begin{pmatrix}
    0 & -q_3 & q_2 \\
    q_3 & 0 & -q_1 \\
    -q_2 & q_1 & 0
\end{pmatrix} , \qquad P(q) g = q \times g ,
```
which satisfies ``P(q) \nabla C(q) = q \times q = 0``.

The initial condition and the default parameters are taken from [bajars2023locally](@cite).
"""
module RigidBody

using GeometricEquations
using GeometricSolutions
using Parameters

export odeproblem, odeensemble, poissonodeproblem
export hamiltonian, casimir, ∇H!, poisson_action!

const DEFAULT_TIMESPAN = (0.0, 100.0)
const DEFAULT_TIMESTEP = 0.1

default_parameters(::Type{T} = Float64) where {T} = (
    I₁ = T(2.0),
    I₂ = T(1.0),
    I₃ = T(2.0 / 3.0)
)

const q₀ = [cos(1.1), 0.0, sin(1.1)]
const q₁ = [cos(2.1), 0.0, sin(2.1)]
const q₂ = [cos(2.2), 0.0, sin(2.2)]

@noinline function _throw_length_mismatch(fname::AbstractString, got::Int, expected::Int)
    throw(ArgumentError("$fname requires a vector of length $expected, got $got"))
end

@inline function _check_length(x, expected::Int, fname::AbstractString)
    length(x) == expected || _throw_length_mismatch(fname, length(x), expected)
    nothing
end

function _validate_parameters(params)
    @unpack I₁, I₂, I₃ = params
    (isfinite(I₁) && I₁ > 0) ||
        throw(ArgumentError("principal moment of inertia I₁ must be finite and positive, got $I₁"))
    (isfinite(I₂) && I₂ > 0) ||
        throw(ArgumentError("principal moment of inertia I₂ must be finite and positive, got $I₂"))
    (isfinite(I₃) && I₃ > 0) ||
        throw(ArgumentError("principal moment of inertia I₃ must be finite and positive, got $I₃"))
    nothing
end

function _validate_ensemble_samples(samples)
    if samples isa AbstractVector{<:Number}
        length(samples) == 3 ||
            throw(ArgumentError("odeensemble requires length-3 state vectors in samples, got length $(length(samples))"))
    else
        (!isempty(samples) && all(s -> length(s) == 3, samples)) ||
            throw(ArgumentError("odeensemble requires length-3 state vectors in samples"))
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
    hamiltonian(t, q, params)

Rotational kinetic energy
``H(q) = \frac{1}{2}(q_1^2 / I_1 + q_2^2 / I_2 + q_3^2 / I_3)`` of the free rigid body.
"""
function hamiltonian(t, q, params)
    _check_length(q, 3, "hamiltonian")
    @unpack I₁, I₂, I₃ = params
    @inbounds (q[1]^2 / I₁ + q[2]^2 / I₂ + q[3]^2 / I₃) / 2
end

@doc raw"""
    casimir(t, q, params)

Casimir invariant ``C(q) = \frac{1}{2}(q_1^2 + q_2^2 + q_3^2)`` of the
``\mathfrak{so}(3)^*`` Lie–Poisson bracket.
"""
function casimir(t, q, params)
    _check_length(q, 3, "casimir")
    @inbounds (q[1]^2 + q[2]^2 + q[3]^2) / 2
end

@doc raw"""
    ∇H!(g, t, q, params)

In-place gradient of the rigid-body Hamiltonian,
``\nabla H(q) = (q_1 / I_1, \, q_2 / I_2, \, q_3 / I_3)^\top``.
"""
function ∇H!(g, t, q, params)
    _check_length(g, 3, "∇H!")
    _check_length(q, 3, "∇H!")
    @unpack I₁, I₂, I₃ = params
    @inbounds begin
        q₁ = q[1]
        q₂ = q[2]
        q₃ = q[3]
        g[1] = q₁ / I₁
        g[2] = q₂ / I₂
        g[3] = q₃ / I₃
    end
    nothing
end

@doc raw"""
    poisson_action!(out, t, q, g, params)

Compute the ``\mathfrak{so}(3)^*`` Lie–Poisson bracket action
``\text{out} = P(q) g = q \times g`` in place with zero allocations. Aliasing-safe.
"""
function poisson_action!(out, t, q, g, params)
    _check_length(out, 3, "poisson_action!")
    _check_length(q, 3, "poisson_action!")
    _check_length(g, 3, "poisson_action!")
    @inbounds begin
        q₁ = q[1]
        q₂ = q[2]
        q₃ = q[3]
        g₁ = g[1]
        g₂ = g[2]
        g₃ = g[3]
        out[1] = q₂ * g₃ - q₃ * g₂
        out[2] = q₃ * g₁ - q₁ * g₃
        out[3] = q₁ * g₂ - q₂ * g₁
    end
    nothing
end

function rigid_body_v(v, t, q, params)
    _check_length(v, 3, "rigid_body_v")
    _check_length(q, 3, "rigid_body_v")
    @unpack I₁, I₂, I₃ = params
    A = (I₂ - I₃) / (I₂ * I₃)
    B = (I₃ - I₁) / (I₃ * I₁)
    C = (I₁ - I₂) / (I₁ * I₂)
    @inbounds begin
        q₁ = q[1]
        q₂ = q[2]
        q₃ = q[3]
        v[1] = A * q₂ * q₃
        v[2] = B * q₁ * q₃
        v[3] = C * q₁ * q₂
    end

    nothing
end

const INVARIANTS = (h = hamiltonian, c = casimir)

function odeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    length(q₀) == 3 ||
        throw(ArgumentError("odeproblem requires a length-3 state vector q₀, got length $(length(q₀))"))
    _validate_parameters(parameters)
    ODEProblem(rigid_body_v, timespan, timestep, q₀;
        invariants = INVARIANTS, parameters = parameters)
end

function odeensemble(samples = [q₀, q₁, q₂]; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    _validate_ensemble_samples(samples)
    _validate_ensemble_parameters(parameters)
    ODEEnsemble(rigid_body_v, timespan, timestep, samples;
        invariants = INVARIANTS, parameters = parameters)
end

@doc raw"""
    poissonodeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Lie–Poisson ODE problem (`PoissonODEProblem`) for the free rigid body with state-dependent
bracket [`poisson_action!`](@ref), Hamiltonian [`hamiltonian`](@ref), gradient [`∇H!`](@ref),
and conserved invariants `h` (energy) and `c` (Casimir).
"""
function poissonodeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    length(q₀) == 3 ||
        throw(ArgumentError("poissonodeproblem requires a length-3 state vector q₀, got length $(length(q₀))"))
    _validate_parameters(parameters)
    PoissonODEProblem(poisson_action!, hamiltonian, timespan, timestep, q₀;
        ∇H = ∇H!, v = rigid_body_v, constant_bracket = false,
        invariants = INVARIANTS, parameters = parameters)
end

end
