@doc raw"""
# Chaplygin Sleigh

Classic nonholonomic mechanical system describing a rigid body of mass ``m`` and moment of
inertia ``I`` (about its center of mass) sliding on a horizontal plane with a knife-edge blade
located at distance ``a`` behind the center of mass [bloch2015nonholonomic](@cite).

In center-of-mass coordinates ``q = (x, y, \theta)^\top \in \mathrm{SE}(2)``, the knife-edge
contact point lies at ``(x - a \cos\theta, y - a \sin\theta)`` and cannot move laterally,
imposing the nonholonomic velocity constraint
```math
-\sin(\theta)\,\dot{x} + \cos(\theta)\,\dot{y} - a\,\dot{\theta} = 0 .
```

The module provides three equivalent formulations:

* [`odeproblem`](@ref) (and [`odeensemble`](@ref)): the 5D nonholonomic ODE on
  ``z = (x, y, \theta, v, \omega)^\top``, where ``v = \dot{x}\cos\theta + \dot{y}\sin\theta`` is
  the forward speed along the blade and ``\omega = \dot{\theta}`` is the angular velocity:
  ```math
  \begin{aligned}
      \dot{x} &= v \cos\theta - a \omega \sin\theta , \\
      \dot{y} &= v \sin\theta + a \omega \cos\theta , \\
      \dot{\theta} &= \omega , \\
      \dot{v} &= a \omega^2 , \\
      \dot{\omega} &= -\frac{m a}{I + m a^2} v \omega .
  \end{aligned}
  ```
* [`pdaeproblem`](@ref): the partitioned Lagrange–d'Alembert DAE (`PDAEProblem`) on
  ``q = (x, y, \theta)^\top``, ``p = (p_x, p_y, p_\theta)^\top = (m\dot{x}, m\dot{y}, I\dot{\theta})^\top``
  with scalar multiplier ``\lambda`` enforcing
  ``\phi(q, p) = -\frac{\sin\theta}{m} p_x + \frac{\cos\theta}{m} p_y - \frac{a}{I} p_\theta = 0``.
* [`daeproblem`](@ref): the same Lagrange–d'Alembert system packaged as a 6D `DAEProblem` on
  ``z = (x, y, \theta, p_x, p_y, p_\theta)^\top`` and ``\lambda``, directly integrable with
  projection methods such as `SymmetricProjection(Gauss(2))` and `MidpointProjection(Gauss(2))`.

Because the constraint force does zero virtual work, the kinetic energy ``H`` is conserved along
every solution, while the nonholonomic dynamics contracts phase-space volume and drives generic
trajectories (for ``a > 0``) asymptotically to straight-line forward motion
``(v, \omega) \to (+\sqrt{2H / m}, 0)``.

System parameters:
* `m`: sleigh mass (default `1.0`)
* `I`: moment of inertia about the center of mass (default `1.0`)
* `a`: offset from the knife-edge contact point to the center of mass (default `1.0`)
"""
module ChaplyginSleigh

using GeometricEquations: DAEProblem, ODEEnsemble, ODEProblem, PDAEProblem
using Parameters: @unpack

export odeproblem, odeensemble, daeproblem, pdaeproblem
export hamiltonian, constraint, consistent_momenta, consistent_multiplier
export default_parameters

const DEFAULT_TIMESPAN = (0.0, 10.0)
const DEFAULT_TIMESTEP = 0.01

"""
    default_parameters(::Type{T} = Float64)

Default parameters `(m, I, a)` for the Chaplygin sleigh with element type `T`.
"""
default_parameters(::Type{T} = Float64) where {T} = (
    m = T(1.0),
    I = T(1.0),
    a = T(1.0)
)

@noinline function _throw_length_mismatch(fname::AbstractString, got::Int, expected::Int)
    throw(ArgumentError("$fname requires a vector of length $expected, got $got"))
end

@inline function _check_length(x, expected::Int, fname::AbstractString)
    length(x) == expected || _throw_length_mismatch(fname, length(x), expected)
    nothing
end

function _validate_parameters(params)
    @unpack m, I, a = params
    (isfinite(m) && m > 0) ||
        throw(ArgumentError("mass m must be finite and positive, got $m"))
    (isfinite(I) && I > 0) ||
        throw(ArgumentError("moment of inertia I must be finite and positive, got $I"))
    isfinite(a) ||
        throw(ArgumentError("center-of-mass offset a must be finite, got $a"))
    nothing
end

"""
    consistent_momenta(θ, v, ω, params = default_parameters())

Compute the canonical momenta ``p = (p_x, p_y, p_\\theta)`` satisfying the no-slip constraint
for heading ``\\theta``, forward speed ``v``, and angular velocity ``\\omega``.
"""
function consistent_momenta(θ, v, ω, params = default_parameters())
    @unpack m, I, a = params
    s, c = sincos(θ)
    return [m * (v * c - a * ω * s), m * (v * s + a * ω * c), I * ω]
end

"""
    consistent_multiplier(v, ω, params = default_parameters())

Compute the Lagrange multiplier ``\\lambda = \\frac{m I}{I + m a^2} v \\omega`` enforcing the
no-slip constraint along a trajectory with forward speed ``v`` and angular velocity ``\\omega``.
"""
function consistent_multiplier(v, ω, params = default_parameters())
    @unpack m, I, a = params
    return (m * I / (I + m * a^2)) * v * ω
end

# Default initial condition: slight backward velocity with spin, producing the classic cusp turn
# followed by asymptotic straight-line forward motion.
const z₀ = [0.0, 0.0, 0.0, -0.5, 1.0]
const z₁ = [0.0, 0.0, 0.0, 0.5, 1.0]
const z₂ = [0.0, 0.0, 0.0, -1.0, 0.8]

const q₀_pdae = [0.0, 0.0, 0.0]
const p₀_pdae = consistent_momenta(0.0, -0.5, 1.0, default_parameters())
const λ₀_pdae = [consistent_multiplier(-0.5, 1.0, default_parameters())]
const z₀_dae = vcat(q₀_pdae, p₀_pdae)

function _default_pdae_state(θ, params)
    T = promote_type(typeof(float(θ)), typeof(float(params.m)),
        typeof(float(params.I)), typeof(float(params.a)))
    v = T(-0.5)
    ω = T(1.0)
    return (
        consistent_momenta(T(θ), v, ω, params),
        [consistent_multiplier(v, ω, params)]
    )
end

@doc raw"""
    hamiltonian(t, z, params)
    hamiltonian(t, q, p, params)

Kinetic energy of the Chaplygin sleigh.

* For the 5-component reduced state ``z = (x, y, \theta, v, \omega)``:
  ``H = \frac{1}{2} m v^2 + \frac{1}{2} (I + m a^2) \omega^2``.
* For the 6-component DAE state ``z = (x, y, \theta, p_x, p_y, p_\theta)`` or partitioned
  ``(q, p)``: ``H = \frac{p_x^2 + p_y^2}{2m} + \frac{p_\theta^2}{2I}``.
"""
function hamiltonian(t, z, params)
    @unpack m, I, a = params
    n = length(z)
    if n == 5
        @inbounds v, ω = z[4], z[5]
        return (m * v^2 + (I + m * a^2) * ω^2) / 2
    elseif n == 6
        @inbounds px, py, pθ = z[4], z[5], z[6]
        return (px^2 + py^2) / (2 * m) + pθ^2 / (2 * I)
    else
        throw(ArgumentError("hamiltonian requires a state vector of length 5 or 6, got $n"))
    end
end

function hamiltonian(t, q, p, params)
    _check_length(q, 3, "hamiltonian")
    _check_length(p, 3, "hamiltonian")
    @unpack m, I = params
    @inbounds return (p[1]^2 + p[2]^2) / (2 * m) + p[3]^2 / (2 * I)
end

@doc raw"""
    constraint(t, q, p, params)
    constraint(t, z, params)

Scalar nonholonomic no-slip residual
``\phi(q, p) = -\frac{\sin\theta}{m} p_x + \frac{\cos\theta}{m} p_y - \frac{a}{I} p_\theta``.
"""
function constraint(t, q, p, params)
    _check_length(q, 3, "constraint")
    _check_length(p, 3, "constraint")
    @unpack m, I, a = params
    @inbounds begin
        s, c = sincos(q[3])
        return -s * p[1] / m + c * p[2] / m - a * p[3] / I
    end
end

function constraint(t, z, params)
    _check_length(z, 6, "constraint")
    @unpack m, I, a = params
    @inbounds begin
        s, c = sincos(z[3])
        return -s * z[4] / m + c * z[5] / m - a * z[6] / I
    end
end

# -------------------------------------------------------------------------------------------------
# Hand-written zero-allocation vector fields and constraints
# -------------------------------------------------------------------------------------------------

function chaplygin_sleigh_ode_v(dz, t, z, params)
    _check_length(dz, 5, "chaplygin_sleigh_ode_v")
    _check_length(z, 5, "chaplygin_sleigh_ode_v")
    @unpack m, I, a = params
    @inbounds begin
        θ = z[3]
        v = z[4]
        ω = z[5]
        s, c = sincos(θ)
        dz[1] = v * c - a * ω * s
        dz[2] = v * s + a * ω * c
        dz[3] = ω
        dz[4] = a * ω * ω
        dz[5] = -(m * a / (I + m * a^2)) * v * ω
    end
    nothing
end

function chaplygin_sleigh_pdae_v(v, t, q, p, params)
    _check_length(v, 3, "chaplygin_sleigh_pdae_v")
    _check_length(p, 3, "chaplygin_sleigh_pdae_v")
    @unpack m, I = params
    @inbounds begin
        v[1] = p[1] / m
        v[2] = p[2] / m
        v[3] = p[3] / I
    end
    nothing
end

function chaplygin_sleigh_pdae_f(f, t, q, p, params)
    _check_length(f, 3, "chaplygin_sleigh_pdae_f")
    fill!(f, zero(eltype(f)))
    nothing
end

function chaplygin_sleigh_pdae_u(u, t, q, p, λ, params)
    _check_length(u, 3, "chaplygin_sleigh_pdae_u")
    fill!(u, zero(eltype(u)))
    nothing
end

function chaplygin_sleigh_pdae_g(g, t, q, p, λ, params)
    _check_length(g, 3, "chaplygin_sleigh_pdae_g")
    _check_length(q, 3, "chaplygin_sleigh_pdae_g")
    _check_length(λ, 1, "chaplygin_sleigh_pdae_g")
    @unpack a = params
    @inbounds begin
        s, c = sincos(q[3])
        λ₁ = λ[1]
        g[1] = -s * λ₁
        g[2] = c * λ₁
        g[3] = -a * λ₁
    end
    nothing
end

function chaplygin_sleigh_pdae_ϕ(ϕ, t, q, p, params)
    _check_length(ϕ, 1, "chaplygin_sleigh_pdae_ϕ")
    @inbounds ϕ[1] = constraint(t, q, p, params)
    nothing
end

function chaplygin_sleigh_dae_v(v, t, z, params)
    _check_length(v, 6, "chaplygin_sleigh_dae_v")
    _check_length(z, 6, "chaplygin_sleigh_dae_v")
    @unpack m, I = params
    zero_T = zero(eltype(v))
    @inbounds begin
        v[1] = z[4] / m
        v[2] = z[5] / m
        v[3] = z[6] / I
        v[4] = zero_T
        v[5] = zero_T
        v[6] = zero_T
    end
    nothing
end

function chaplygin_sleigh_dae_u(u, t, z, λ, params)
    _check_length(u, 6, "chaplygin_sleigh_dae_u")
    _check_length(z, 6, "chaplygin_sleigh_dae_u")
    _check_length(λ, 1, "chaplygin_sleigh_dae_u")
    @unpack a = params
    zero_T = zero(eltype(u))
    @inbounds begin
        s, c = sincos(z[3])
        λ₁ = λ[1]
        u[1] = zero_T
        u[2] = zero_T
        u[3] = zero_T
        u[4] = -s * λ₁
        u[5] = c * λ₁
        u[6] = -a * λ₁
    end
    nothing
end

function chaplygin_sleigh_dae_ϕ(ϕ, t, z, params)
    _check_length(ϕ, 1, "chaplygin_sleigh_dae_ϕ")
    @inbounds ϕ[1] = constraint(t, z, params)
    nothing
end

function _validate_ensemble_samples(samples)
    if samples isa AbstractVector{<:Number}
        length(samples) == 5 ||
            throw(ArgumentError("odeensemble requires length-5 state vectors in samples, got length $(length(samples))"))
    else
        (!isempty(samples) && all(s -> length(s) == 5, samples)) ||
            throw(ArgumentError("odeensemble requires length-5 state vectors in samples"))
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

const INVARIANTS = (h = hamiltonian,)

"""
    odeproblem(z₀ = z₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Five-dimensional nonholonomic ODE problem (`ODEProblem`) for the Chaplygin sleigh on
``z = (x, y, \\theta, v, \\omega)`` with kinetic-energy invariant `h`.
"""
function odeproblem(z₀ = z₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    length(z₀) == 5 ||
        throw(ArgumentError("odeproblem requires a length-5 state vector z₀, got length $(length(z₀))"))
    _validate_parameters(parameters)
    ODEProblem(chaplygin_sleigh_ode_v, timespan, timestep, z₀;
        invariants = INVARIANTS, parameters = parameters)
end

"""
    odeensemble(samples = [z₀, z₁, z₂]; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

ODE ensemble (`ODEEnsemble`) for the Chaplygin sleigh with varying initial conditions and/or
parameters.
"""
function odeensemble(samples = [z₀, z₁, z₂]; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    _validate_ensemble_samples(samples)
    _validate_ensemble_parameters(parameters)
    ODEEnsemble(chaplygin_sleigh_ode_v, timespan, timestep, samples;
        invariants = INVARIANTS, parameters = parameters)
end

"""
    daeproblem(z₀ = nothing, λ₀ = nothing; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Six-dimensional constrained Lagrange–d'Alembert DAE problem (`DAEProblem`) for the Chaplygin
sleigh on ``z = (x, y, \\theta, p_x, p_y, p_\\theta)`` with scalar multiplier ``\\lambda``
enforcing the no-slip constraint. Integrates directly with projection methods such as
`SymmetricProjection(Gauss(2))` and `MidpointProjection(Gauss(2))`.

When `z₀` or `λ₀` is omitted (`nothing`), consistent initial momenta and multiplier for
``(q_0, v_0, \\omega_0) = ([0, 0, 0], -0.5, 1.0)`` are computed from `parameters`.
"""
function daeproblem(z₀ = nothing, λ₀ = nothing; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    _validate_parameters(parameters)
    if z₀ === nothing || λ₀ === nothing
        p_def, λ_def = _default_pdae_state(zero(parameters.m), parameters)
        if z₀ === nothing
            z₀ = vcat(zeros(eltype(p_def), 3), p_def)
        end
        if λ₀ === nothing
            λ₀ = λ_def
        end
    end
    length(z₀) == 6 ||
        throw(ArgumentError("daeproblem requires a length-6 state vector z₀, got length $(length(z₀))"))
    length(λ₀) == 1 ||
        throw(ArgumentError("daeproblem requires a length-1 multiplier vector λ₀, got length $(length(λ₀))"))
    DAEProblem(chaplygin_sleigh_dae_v, chaplygin_sleigh_dae_u, chaplygin_sleigh_dae_ϕ,
        timespan, timestep, z₀, λ₀; invariants = INVARIANTS, parameters = parameters)
end

"""
    pdaeproblem(q₀ = q₀_pdae, p₀ = nothing, λ₀ = nothing; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Partitioned Lagrange–d'Alembert DAE problem (`PDAEProblem`) for the Chaplygin sleigh on
``q = (x, y, \\theta)``, ``p = (p_x, p_y, p_\\theta)``, and scalar multiplier ``\\lambda``
enforcing the no-slip constraint.

When `p₀` or `λ₀` is omitted (`nothing`), consistent initial momenta and multiplier for
``(\\theta_0, v_0, \\omega_0) = (q_0[3], -0.5, 1.0)`` are computed from `parameters`.
"""
function pdaeproblem(q₀ = q₀_pdae, p₀ = nothing, λ₀ = nothing; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    _validate_parameters(parameters)
    length(q₀) == 3 ||
        throw(ArgumentError("pdaeproblem requires a length-3 configuration vector q₀, got length $(length(q₀))"))
    if p₀ === nothing || λ₀ === nothing
        p_def, λ_def = _default_pdae_state(q₀[3], parameters)
        if p₀ === nothing
            p₀ = p_def
        end
        if λ₀ === nothing
            λ₀ = λ_def
        end
    end
    length(p₀) == 3 ||
        throw(ArgumentError("pdaeproblem requires a length-3 momentum vector p₀, got length $(length(p₀))"))
    length(λ₀) == 1 ||
        throw(ArgumentError("pdaeproblem requires a length-1 multiplier vector λ₀, got length $(length(λ₀))"))
    PDAEProblem(chaplygin_sleigh_pdae_v, chaplygin_sleigh_pdae_f,
        chaplygin_sleigh_pdae_u, chaplygin_sleigh_pdae_g, chaplygin_sleigh_pdae_ϕ,
        timespan, timestep, q₀, p₀, λ₀; invariants = INVARIANTS, parameters = parameters)
end

end
