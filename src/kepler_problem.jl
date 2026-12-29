@doc raw"""
# Kepler Problem

Gravitational two-body problem in reduced coordinates on ``(q, p) \in \mathbb{R}^d \times \mathbb{R}^d``
(``d \ge 2``, defaulting to the planar ``d = 2`` case), with Hamiltonian
```math
H(q, p) = \frac{\|p\|^2}{2m} - \frac{\mu}{\|q\|}
```
and regular Lagrangian
```math
L(q, \dot{q}) = \frac{m}{2} \|\dot{q}\|^2 + \frac{\mu}{\|q\|} .
```

The system is super-integrable: it conserves the total energy ``H``, the angular momentum
``L`` (the scalar ``q_1 p_2 - q_2 p_1`` in 2D and the vector ``q \times p`` in 3D), and the
Laplace–Runge–Lenz vector
```math
A(q, p) = \frac{1}{m}\bigl(\|p\|^2 q - (q \cdot p)\, p\bigr) - \mu \frac{q}{\|q\|} ,
```
which equals ``\frac{1}{m} (p \times L) - \mu \frac{q}{\|q\|}`` in 2D and 3D.

System parameters:
* `m`: reduced mass (default `1.0`)
* `μ`: gravitational parameter ``G M m`` (default `1.0`)

Default initial conditions place the body at perihelion of a planar ellipse with eccentricity
``e = 0.6`` and semi-major axis ``a = 1``: ``q_0 = [1 - e, 0] = [0.4, 0.0]`` and
``p_0 = [0, \sqrt{(1 + e)/(1 - e)}] = [0.0, 2.0]``, giving ``H = -0.5``, ``L = 0.8``,
``A = [0.6, 0.0]``, and orbital period ``T = 2\pi``.
"""
module KeplerProblem

using GeometricEquations: HODEEnsemble, HODEProblem, LODEProblem, ODEProblem
using LinearAlgebra: dot
using Parameters: @unpack

export hamiltonian, lagrangian, angular_momentum, angular_momentum_norm, runge_lenz
export hodeproblem, hodeensemble, lodeproblem, odeproblem
export default_parameters

const DEFAULT_TIMESPAN = (0.0, 20.0)
const DEFAULT_TIMESTEP = 0.01

const e₀ = 0.6
const q₀ = [1.0 - e₀, 0.0]
const p₀ = [0.0, sqrt((1.0 + e₀) / (1.0 - e₀))]
const z₀ = vcat(q₀, p₀)

default_parameters(::Type{T} = Float64) where {T} = (m = T(1.0), μ = T(1.0))

function _check_qp_dims(q, p, fname::AbstractString)
    d = length(q)
    d == length(p) && d >= 2 ||
        throw(ArgumentError("$fname requires equal-length vectors of dimension d >= 2, got ($(length(q)), $(length(p)))"))
    return d
end

function _check_z_dim(z, fname::AbstractString)
    n = length(z)
    iseven(n) && n >= 4 ||
        throw(ArgumentError("$fname requires an even-length state vector of length >= 4, got $n"))
    return n ÷ 2
end

@doc raw"""
    hamiltonian(t, q, p, params)
    hamiltonian(t, z, params)

Hamiltonian of the Kepler problem,
```math
H(q, p) = \frac{\|p\|^2}{2m} - \frac{\mu}{\|q\|} .
```
The three-argument form takes the stacked phase-space vector ``z = [q; p]``.
"""
function hamiltonian(t, q, p, params)
    @unpack m, μ = params
    return sum(abs2, p) / (2 * m) - μ / sqrt(sum(abs2, q))
end

function hamiltonian(t, z, params)
    d = _check_z_dim(z, "hamiltonian")
    q = @view z[1:d]
    p = @view z[(d + 1):(2d)]
    return hamiltonian(t, q, p, params)
end

@doc raw"""
    lagrangian(t, q, q̇, params)

Lagrangian of the Kepler problem,
```math
L(q, \dot{q}) = \frac{m}{2} \|\dot{q}\|^2 + \frac{\mu}{\|q\|} .
```
"""
function lagrangian(t, q, q̇, params)
    @unpack m, μ = params
    return m * sum(abs2, q̇) / 2 + μ / sqrt(sum(abs2, q))
end

@doc raw"""
    angular_momentum(t, q, p, params)
    angular_momentum(t, z, params)

Orbital angular momentum of the Kepler problem: the scalar ``q_1 p_2 - q_2 p_1`` in 2D and the
3-vector ``q \times p`` in 3D. The three-argument form takes the stacked state ``z = [q; p]``.
"""
function angular_momentum(t, q, p, params)
    d = length(q)
    d == length(p) ||
        throw(ArgumentError("angular_momentum requires equal-length q and p, got ($(length(q)), $(length(p)))"))
    if d == 2
        return q[1] * p[2] - q[2] * p[1]
    elseif d == 3
        return [
            q[2] * p[3] - q[3] * p[2],
            q[3] * p[1] - q[1] * p[3],
            q[1] * p[2] - q[2] * p[1]
        ]
    else
        throw(ArgumentError("angular_momentum is defined for d = 2 or d = 3, got d = $d"))
    end
end

function angular_momentum(t, z, params)
    d = _check_z_dim(z, "angular_momentum")
    q = @view z[1:d]
    p = @view z[(d + 1):(2d)]
    return angular_momentum(t, q, p, params)
end

@doc raw"""
    angular_momentum_norm(t, q, p, params)
    angular_momentum_norm(t, z, params)

Scalar magnitude ``\|L\|`` of the orbital angular momentum in 2D or 3D. Attached as the scalar
`:L` invariant on 3D problems where `angular_momentum` returns a vector.
"""
function angular_momentum_norm(t, q, p, params)
    d = length(q)
    d == length(p) ||
        throw(ArgumentError("angular_momentum_norm requires equal-length q and p, got ($(length(q)), $(length(p)))"))
    if d == 2
        return abs(q[1] * p[2] - q[2] * p[1])
    elseif d == 3
        L₁ = q[2] * p[3] - q[3] * p[2]
        L₂ = q[3] * p[1] - q[1] * p[3]
        L₃ = q[1] * p[2] - q[2] * p[1]
        return sqrt(L₁^2 + L₂^2 + L₃^2)
    else
        throw(ArgumentError("angular_momentum_norm is defined for d = 2 or d = 3, got d = $d"))
    end
end

function angular_momentum_norm(t, z, params)
    d = _check_z_dim(z, "angular_momentum_norm")
    q = @view z[1:d]
    p = @view z[(d + 1):(2d)]
    return angular_momentum_norm(t, q, p, params)
end

@doc raw"""
    runge_lenz(t, q, p, params)
    runge_lenz(t, z, params)

Laplace–Runge–Lenz vector of the Kepler problem in dimension ``d \ge 2``,
```math
A(q, p) = \frac{1}{m}\bigl(\|p\|^2 q - (q \cdot p)\, p\bigr) - \mu \frac{q}{\|q\|} ,
```
which coincides with ``\frac{1}{m}(p \times L) - \mu \frac{q}{\|q\|}`` in 2D and 3D.
The three-argument form takes the stacked state ``z = [q; p]``.
"""
function runge_lenz(t, q, p, params)
    @unpack m, μ = params
    _check_qp_dims(q, p, "runge_lenz")
    p² = sum(abs2, p)
    qp = dot(q, p)
    r = sqrt(sum(abs2, q))
    inv_m = inv(m)
    c_q = p² * inv_m - μ / r
    c_p = -qp * inv_m
    return [c_q * q[i] + c_p * p[i] for i in eachindex(q, p)]
end

function runge_lenz(t, z, params)
    d = _check_z_dim(z, "runge_lenz")
    q = @view z[1:d]
    p = @view z[(d + 1):(2d)]
    return runge_lenz(t, q, p, params)
end

# -------------------------------------------------------------------------------------------------
# Hand-written zero-allocation vector fields
# -------------------------------------------------------------------------------------------------

function kepler_v(v, t, q, p, params)
    @unpack m = params
    inv_m = inv(m)
    @inbounds for i in eachindex(v, p)
        v[i] = p[i] * inv_m
    end
    nothing
end

function kepler_f(f, t, q, w, params)
    @unpack μ = params
    r² = zero(promote_type(eltype(q), typeof(μ)))
    @inbounds for i in eachindex(q)
        r² += q[i] * q[i]
    end
    c = -μ / (r² * sqrt(r²))
    @inbounds for i in eachindex(f, q)
        f[i] = c * q[i]
    end
    nothing
end

function kepler_ϑ(Θ, t, q, w, params)
    @unpack m = params
    @inbounds for i in eachindex(Θ, w)
        Θ[i] = m * w[i]
    end
    nothing
end

function kepler_g(g, t, q, λ, params)
    @inbounds for i in eachindex(g, λ)
        g[i] = λ[i]
    end
    nothing
end

kepler_g(g, t, q, w, λ, params) = kepler_g(g, t, q, λ, params)

@noinline function _throw_omega_size(sz, n::Int)
    throw(ArgumentError("kepler_ω! requires a ($(2n), $(2n)) matrix Ω for length(q) = $n, got $sz"))
end

@noinline function _throw_ode_v_dims(nv::Int, nz::Int)
    throw(ArgumentError("kepler_ode_v requires equal-length even state/output vectors of length >= 4, got ($nv, $nz)"))
end

function kepler_ω!(Ω, t, q, params)
    @unpack m = params
    n = length(q)
    size(Ω) == (2n, 2n) || _throw_omega_size(size(Ω), n)
    fill!(Ω, zero(eltype(Ω)))
    @inbounds for i in 1:n
        Ω[i, n + i] = -m
        Ω[n + i, i] = +m
    end
    nothing
end

kepler_ω!(Ω, t, q, w, params) = kepler_ω!(Ω, t, q, params)

function kepler_ode_v(v, t, z, params)
    @unpack m, μ = params
    n = length(z)
    (iseven(n) && n >= 4 && length(v) == n) || _throw_ode_v_dims(length(v), n)
    d = n ÷ 2
    inv_m = inv(m)
    r² = zero(promote_type(eltype(z), typeof(μ)))
    @inbounds for i in 1:d
        r² += z[i] * z[i]
    end
    c = -μ / (r² * sqrt(r²))
    @inbounds for i in 1:d
        qi = z[i]
        pi = z[d + i]
        v[i] = pi * inv_m
        v[d + i] = c * qi
    end
    nothing
end

# Scalar invariants for GeometricSolutions.compute_invariant_error:
# in 2D `angular_momentum` is scalar, in 3D `angular_momentum_norm` is scalar.
function _invariants(d::Int)
    if d == 2
        return (h = hamiltonian, L = angular_momentum)
    elseif d == 3
        return (h = hamiltonian, L = angular_momentum_norm)
    else
        return (h = hamiltonian,)
    end
end

_sample_dim(q::AbstractVector{<:Number}) = length(q)
function _sample_dim(q::AbstractVector{<:AbstractVector})
    isempty(q) &&
        throw(ArgumentError("hodeensemble requires at least one q₀ sample"))
    return length(q[begin])
end

function _check_ensemble_dims(q₀, p₀)
    d = _sample_dim(q₀)
    d >= 2 || throw(ArgumentError("hodeensemble requires dimension d >= 2, got d = $d"))
    if q₀ isa AbstractVector{<:AbstractVector}
        for (i, q) in pairs(q₀)
            length(q) == d ||
                throw(ArgumentError("q₀ sample $i has length $(length(q)), expected $d"))
        end
    end
    if p₀ isa AbstractVector{<:AbstractVector}
        isempty(p₀) &&
            throw(ArgumentError("hodeensemble requires at least one p₀ sample"))
        for (i, p) in pairs(p₀)
            length(p) == d ||
                throw(ArgumentError("p₀ sample $i has length $(length(p)), expected $d"))
        end
    else
        length(p₀) == d ||
            throw(ArgumentError("p₀ has length $(length(p₀)), expected $d"))
    end
    return d
end

"""
    hodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Canonical Hamiltonian problem (`HODEProblem`) for the Kepler problem in dimension ``d \\ge 2``.
"""
function hodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    d = _check_qp_dims(q₀, p₀, "hodeproblem")
    HODEProblem(kepler_v, kepler_f, hamiltonian, timespan, timestep, q₀, p₀;
        invariants = _invariants(d), parameters = parameters)
end

"""
    hodeensemble(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Hamiltonian ensemble (`HODEEnsemble`) for the Kepler problem with varying initial conditions
and/or parameters.
"""
function hodeensemble(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    d = _check_ensemble_dims(q₀, p₀)
    HODEEnsemble(kepler_v, kepler_f, hamiltonian, timespan, timestep, q₀, p₀;
        invariants = _invariants(d), parameters = parameters)
end

"""
    lodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Regular Lagrangian problem (`LODEProblem`) for the Kepler problem in dimension ``d \\ge 2``.
"""
function lodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    d = _check_qp_dims(q₀, p₀, "lodeproblem")
    LODEProblem(kepler_ϑ, kepler_f, kepler_g, kepler_ω!, lagrangian,
        timespan, timestep, q₀, p₀;
        v̄ = kepler_v, invariants = _invariants(d), parameters = parameters)
end

"""
    odeproblem(z₀ = z₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

First-order ODE problem (`ODEProblem`) for the Kepler problem on the stacked phase-space state
``z = [q; p] \\in \\mathbb{R}^{2d}`` with ``d \\ge 2``.
"""
function odeproblem(z₀ = z₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    d = _check_z_dim(z₀, "odeproblem")
    ODEProblem(kepler_ode_v, timespan, timestep, z₀;
        invariants = _invariants(d), parameters = parameters)
end

end
