@doc raw"""
    InnerSolarSystem

Gravitational ``N``-body model of the Sun and the four terrestrial planets (Mercury, Venus,
Earth–Moon barycenter, and Mars). The system has ``N = 5`` bodies in ``d = 3`` spatial
dimensions, giving 15 degrees of freedom.

`hodeproblem` and `lodeproblem` use hand-written zero-allocation vector fields by default,
computing each of the ``N(N-1)/2 = 10`` pairwise distances once per force evaluation. Passing
`symbolic = true` generates the equations of motion with EulerLagrange instead, which agrees to
round-off and is kept for cross-checking.

The Hamiltonian is
```math
H(q, p) = \frac{1}{2} \sum_{i=1}^{N} \frac{p_i \cdot p_i}{m_i}
        - G \sum_{1 \le j < i \le N} \frac{m_i \, m_j}{\| q_i - q_j \|} ,
```
where ``q_i, p_i \in \mathbb{R}^3`` are the position and momentum of body ``i`` and ``G`` is the
gravitational constant.

System parameters:
* `G`: gravitational constant in units A.U.³ / (M_☉ · day²)
* `m`: vector of body masses ``[m_1, \dots, m_5]`` relative to the solar mass

Planetary mass ratios come from NASA JPL DE440 gravitational parameters. Initial positions (in
A.U.) and velocities (in A.U./day) at epoch J2000.0 (JD 2451545.0, mean ecliptic and equinox of
J2000.0) are computed from NASA JPL Standish Table 1 Keplerian elements and shifted to the
five-body barycentric frame (zero center of mass and zero total linear momentum).
"""
module InnerSolarSystem

using EulerLagrange: HamiltonianSystem, LagrangianSystem,
                     hamiltonian_variables, lagrangian_variables, symbolize
using GeometricEquations: HODEProblem, LODEProblem
using Parameters: @unpack

export hamiltonian, lagrangian, angular_momentum
export hodeproblem, lodeproblem
export hamiltonian_system, lagrangian_system
export default_parameters

const N_BODIES = 5
const N_DIM = 3
const STATE_DIM = N_BODIES * N_DIM

const DEFAULT_TIMESTEP = 0.5
const DEFAULT_TIMESPAN = (0.0, 700.0)

# Planetary masses relative to solar mass (NASA JPL DE440 GM ratios)
# Sun
const m₁ = 1.0
const q₁ = [1.8697948814091786e-6, -2.7819925007363695e-6, -8.519127964815614e-8]
const q̇₁ = [4.658405589266056e-8, 5.5468032228195316e-8, 1.1074850718512323e-9]

# Mercury
const m₂ = 1.6601208254589484e-7
const q₂ = [-0.13008675060411629, -0.44729511859459264, -0.024598904906060592]
const q̇₂ = [0.021366321782308625, -0.0064478391169969715, -0.0024878353977386388]

# Venus
const m₃ = 2.447838287796944e-6
const q₃ = [-0.7183144858431902, -0.032709443628621694, 0.0410155391570153]
const q̇₃ = [0.0007988761044812336, -0.020294793442836228, -0.00032346496060387306]

# Earth-Moon barycenter
const m₄ = 3.0404326480734793e-6
const q₄ = [-0.17716937930974389, 0.9672117029744466, -3.436405736570316e-7]
const q̇₄ = [-0.0172030969563699, -0.0031642038847176004, 1.9530065239075684e-9]

# Mars system
const m₅ = 3.2271560829322774e-7
const q₅ = [1.3906682715539835, -0.013713981707037895, -0.034468017540356534]
const q̇₅ = [0.0006761825107626063, 0.015187701103214012, 0.00030153372938946537]

const q₀ = [q₁; q₂; q₃; q₄; q₅]
const p₀ = [m₁ * q̇₁; m₂ * q̇₂; m₃ * q̇₃; m₄ * q̇₄; m₅ * q̇₅]

@doc raw"Default gravitational constant G in A.U.³ / (M_☉ · day²)."
const G = 2.95912208286e-4

"""
    default_parameters(::Type{T} = Float64)

Default parameters `(G, m)` for the five-body inner solar system with element type `T`.
"""
default_parameters(::Type{T} = Float64) where {T} = (
    G = T(G),
    m = T[m₁, m₂, m₃, m₄, m₅]
)

@noinline function _throw_state_length(fname::AbstractString, got)
    throw(ArgumentError("$fname requires a vector of length $STATE_DIM, got $got"))
end

@inline function _check_state_length(x, fname::AbstractString)
    length(x) == STATE_DIM || _throw_state_length(fname, length(x))
    nothing
end

function _validate_parameters(params)
    @unpack G, m = params
    (isfinite(G) && G > 0) ||
        throw(ArgumentError("gravitational constant G must be finite and positive, got $G"))
    length(m) == N_BODIES ||
        throw(ArgumentError("mass vector m must have length $N_BODIES, got $(length(m))"))
    all(mi -> isfinite(mi) && mi > 0, m) ||
        throw(ArgumentError("all body masses in m must be finite and positive"))
    nothing
end

function v̄(v, t, q, p, params)
    _check_state_length(v, "v̄")
    _check_state_length(p, "v̄")
    @unpack m = params
    @inbounds for i in 1:N_BODIES
        inv_mi = inv(m[i])
        v[N_DIM * i - 2] = p[N_DIM * i - 2] * inv_mi
        v[N_DIM * i - 1] = p[N_DIM * i - 1] * inv_mi
        v[N_DIM * i] = p[N_DIM * i] * inv_mi
    end
    nothing
end

function T(p::AbstractVector, params::NamedTuple)
    _check_state_length(p, "T")
    @unpack m = params
    T_acc = promote_type(eltype(p), eltype(m))
    s = zero(T_acc)
    @inbounds for i in 1:N_BODIES
        p1 = p[N_DIM * i - 2]
        p2 = p[N_DIM * i - 1]
        p3 = p[N_DIM * i]
        s += (p1 * p1 + p2 * p2 + p3 * p3) / m[i]
    end
    return s / 2
end

function V(q::AbstractVector, params::NamedTuple)
    _check_state_length(q, "V")
    @unpack G, m = params
    T_acc = promote_type(eltype(q), typeof(G), eltype(m))
    s = zero(T_acc)
    @inbounds for i in 2:N_BODIES
        qi1 = q[N_DIM * i - 2]
        qi2 = q[N_DIM * i - 1]
        qi3 = q[N_DIM * i]
        mi = m[i]
        for j in 1:(i - 1)
            Δ₁ = qi1 - q[N_DIM * j - 2]
            Δ₂ = qi2 - q[N_DIM * j - 1]
            Δ₃ = qi3 - q[N_DIM * j]
            s += G * mi * m[j] / sqrt(Δ₁^2 + Δ₂^2 + Δ₃^2)
        end
    end
    return -s
end

@doc raw"""
    ∇V!(dV, q, params)

Gradient ``\partial V / \partial q`` of the gravitational potential, written into `dV`.
Computes each of the ``N(N-1)/2`` pairwise distances once via Newton's third law with zero
allocations.
"""
function ∇V!(dV, q, params)
    _check_state_length(dV, "∇V!")
    _check_state_length(q, "∇V!")
    @unpack G, m = params
    fill!(dV, zero(eltype(dV)))
    @inbounds for i in 2:N_BODIES
        qi1 = q[N_DIM * i - 2]
        qi2 = q[N_DIM * i - 1]
        qi3 = q[N_DIM * i]
        mi = m[i]
        for j in 1:(i - 1)
            Δ₁ = qi1 - q[N_DIM * j - 2]
            Δ₂ = qi2 - q[N_DIM * j - 1]
            Δ₃ = qi3 - q[N_DIM * j]
            r² = Δ₁^2 + Δ₂^2 + Δ₃^2
            c = G * mi * m[j] / (r² * sqrt(r²))
            dV[N_DIM * i - 2] += c * Δ₁
            dV[N_DIM * i - 1] += c * Δ₂
            dV[N_DIM * i] += c * Δ₃
            dV[N_DIM * j - 2] -= c * Δ₁
            dV[N_DIM * j - 1] -= c * Δ₂
            dV[N_DIM * j] -= c * Δ₃
        end
    end
    nothing
end

@doc raw"""
    hamiltonian(t, q, p, params)

Total energy ``H(q, p) = T(p) + V(q)`` of the inner solar system.
"""
function hamiltonian(t, q, p, params)
    return T(p, params) + V(q, params)
end

@doc raw"""
    lagrangian(t, q, q̇, params)

Regular Lagrangian ``L(q, \dot{q}) = \frac{1}{2}\sum_i m_i \|\dot{q}_i\|^2 - V(q)`` of the
inner solar system.
"""
function lagrangian(t, q, q̇, params)
    _check_state_length(q̇, "lagrangian")
    @unpack m = params
    T_acc = promote_type(eltype(q̇), eltype(m))
    s = zero(T_acc)
    @inbounds for i in 1:N_BODIES
        v1 = q̇[N_DIM * i - 2]
        v2 = q̇[N_DIM * i - 1]
        v3 = q̇[N_DIM * i]
        s += m[i] * (v1 * v1 + v2 * v2 + v3 * v3)
    end
    return s / 2 - V(q, params)
end

@doc raw"""
    angular_momentum(t, q, p, params)

Total orbital angular momentum vector ``L(q, p) = \sum_{i=1}^{N} q_i \times p_i \in \mathbb{R}^3``.
"""
function angular_momentum(t, q, p, params)
    _check_state_length(q, "angular_momentum")
    _check_state_length(p, "angular_momentum")
    T_acc = promote_type(eltype(q), eltype(p))
    L₁ = zero(T_acc)
    L₂ = zero(T_acc)
    L₃ = zero(T_acc)
    @inbounds for i in 1:N_BODIES
        q1, q2, q3 = q[N_DIM * i - 2], q[N_DIM * i - 1], q[N_DIM * i]
        p1, p2, p3 = p[N_DIM * i - 2], p[N_DIM * i - 1], p[N_DIM * i]
        L₁ += q2 * p3 - q3 * p2
        L₂ += q3 * p1 - q1 * p3
        L₃ += q1 * p2 - q2 * p1
    end
    return [L₁, L₂, L₃]
end

# -------------------------------------------------------------------------------------------------
# Hand-written zero-allocation vector fields
# -------------------------------------------------------------------------------------------------

inner_solar_system_v(v, t, q, p, params) = v̄(v, t, q, p, params)

function inner_solar_system_f(f, t, q, w, params)
    ∇V!(f, q, params)
    @inbounds for i in eachindex(f)
        f[i] = -f[i]
    end
    nothing
end

function inner_solar_system_ϑ(Θ, t, q, w, params)
    _check_state_length(Θ, "inner_solar_system_ϑ")
    _check_state_length(w, "inner_solar_system_ϑ")
    @unpack m = params
    @inbounds for i in 1:N_BODIES
        mi = m[i]
        Θ[N_DIM * i - 2] = mi * w[N_DIM * i - 2]
        Θ[N_DIM * i - 1] = mi * w[N_DIM * i - 1]
        Θ[N_DIM * i] = mi * w[N_DIM * i]
    end
    nothing
end

function inner_solar_system_g(g, t, q, λ, params)
    _check_state_length(g, "inner_solar_system_g")
    _check_state_length(λ, "inner_solar_system_g")
    @unpack m = params
    @inbounds for i in 1:N_BODIES
        mi = m[i]
        g[N_DIM * i - 2] = mi * λ[N_DIM * i - 2]
        g[N_DIM * i - 1] = mi * λ[N_DIM * i - 1]
        g[N_DIM * i] = mi * λ[N_DIM * i]
    end
    nothing
end

inner_solar_system_g(g, t, q, w, λ, params) = inner_solar_system_g(g, t, q, λ, params)

@doc raw"""
    ω!(Ω, t, q, params)

Lagrange two-form ``\omega = \mathrm{d}\theta`` of this regular ``N``-body Lagrangian,
writing the canonical ``2D \times 2D`` block matrix ``[0 \; -M; \; M \; 0]`` with
``M = \operatorname{diag}(m_1 I_3, \dots, m_5 I_3)`` into `Ω`.
"""
function ω!(Ω, t, q, params)
    @unpack m = params
    size(Ω) == (2 * STATE_DIM, 2 * STATE_DIM) ||
        throw(ArgumentError("ω! requires a ($(2 * STATE_DIM), $(2 * STATE_DIM)) matrix Ω, got $(size(Ω))"))
    fill!(Ω, zero(eltype(Ω)))
    @inbounds for i in 1:N_BODIES
        mi = m[i]
        for k in 0:(N_DIM - 1)
            j = N_DIM * i - 2 + k
            Ω[j, STATE_DIM + j] = -mi
            Ω[STATE_DIM + j, j] = mi
        end
    end
    nothing
end

ω!(Ω, t, q, w, params) = ω!(Ω, t, q, params)

# -------------------------------------------------------------------------------------------------
# Symbolic formulation (EulerLagrange)
# -------------------------------------------------------------------------------------------------

"""
    hamiltonian_system(parameters::NamedTuple)

Build the symbolic `EulerLagrange.HamiltonianSystem` for the five-body inner solar system.
"""
function hamiltonian_system(parameters::NamedTuple)
    t, q, p = hamiltonian_variables(STATE_DIM)
    sparams = symbolize(parameters)
    HamiltonianSystem(hamiltonian(t, q, p, sparams), t, q, p, sparams; nanmath = true)
end

"""
    lagrangian_system(parameters::NamedTuple)

Build the symbolic `EulerLagrange.LagrangianSystem` for the five-body inner solar system.
"""
function lagrangian_system(parameters::NamedTuple)
    t, x, v = lagrangian_variables(STATE_DIM)
    sparams = symbolize(parameters)
    LagrangianSystem(lagrangian(t, x, v, sparams), t, x, v, sparams; nanmath = true)
end

const INVARIANTS = (h = hamiltonian,)

"""
    hodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters(), symbolic = false)

Hamiltonian formulation (`HODEProblem`) of the inner solar system (Sun, Mercury, Venus,
Earth–Moon barycenter, Mars).

With `symbolic = true` the equations of motion are generated with EulerLagrange via
[`hamiltonian_system`](@ref) instead of the hand-written vector fields.
"""
function hodeproblem(q₀ = q₀, p₀ = p₀;
        timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP,
        parameters = default_parameters(),
        symbolic = false)
    _check_state_length(q₀, "hodeproblem")
    _check_state_length(p₀, "hodeproblem")
    _validate_parameters(parameters)
    if symbolic
        HODEProblem(hamiltonian_system(parameters), timespan, timestep, q₀, p₀;
            invariants = INVARIANTS, parameters = parameters)
    else
        HODEProblem(inner_solar_system_v, inner_solar_system_f, hamiltonian,
            timespan, timestep, q₀, p₀; invariants = INVARIANTS, parameters = parameters)
    end
end

"""
    lodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters(), symbolic = false)

Lagrangian formulation (`LODEProblem`) of the inner solar system (Sun, Mercury, Venus,
Earth–Moon barycenter, Mars).

With `symbolic = true` the equations of motion are generated with EulerLagrange via
[`lagrangian_system`](@ref) instead of the hand-written vector fields.
"""
function lodeproblem(q₀ = q₀, p₀ = p₀;
        timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP,
        parameters = default_parameters(),
        symbolic = false)
    _check_state_length(q₀, "lodeproblem")
    _check_state_length(p₀, "lodeproblem")
    _validate_parameters(parameters)
    if symbolic
        LODEProblem(lagrangian_system(parameters), timespan, timestep, q₀, p₀;
            v̄ = v̄, invariants = INVARIANTS, parameters = parameters)
    else
        LODEProblem(inner_solar_system_ϑ, inner_solar_system_f, inner_solar_system_g,
            ω!, lagrangian, timespan, timestep, q₀, p₀;
            v̄ = v̄, invariants = INVARIANTS, parameters = parameters)
    end
end

end
