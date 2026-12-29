@doc raw"""
# Planar Point Vortices with linear one-form

Planar point-vortex dynamics described with a *linearised* one-form — the ``S = 1`` limit of the
deformed `PointVortices` model. It is a constant-bracket non-canonical Hamiltonian (Poisson) system
for ``N \ge 2`` vortices with nonzero circulations ``\Gamma_1, \dots, \Gamma_N`` and state
``z = (x_1, y_1, \dots, x_N, y_N)``, with logarithmic interaction Hamiltonian
```math
H(z) = \frac{1}{4\pi} \sum_{1 \le i < j \le N} \Gamma_i \Gamma_j
       \log\bigl((x_i - x_j)^2 + (y_i - y_j)^2\bigr) ,
```
conserved angular impulse ``I(z) = \frac{1}{2} \sum_{i=1}^N \Gamma_i (x_i^2 + y_i^2)``, and
equations of motion ``\dot{z} = P \nabla H(z)`` where ``P`` is block-diagonal with ``2 \times 2``
blocks ``\begin{pmatrix} 0 & -1/\Gamma_i \\ 1/\Gamma_i & 0 \end{pmatrix}``.

Explicit (`odeproblem`), Poisson (`poissonodeproblem`), canonical Darboux Hamiltonian
(`hodeproblem`), and implicit/variational (`iodeproblem`, `iodeproblem_dg`,
`lodeproblem_formal_lagrangian`) formulations are provided. Passing `parameters = NamedTuple()`
(the default) selects the two-vortex reference configuration with circulations
``(\gamma_1, \gamma_2) = (4.0, 2.0)``; passing `parameters = (Γ = [...],)` selects an arbitrary
``N``-vortex system in `odeproblem`, `poissonodeproblem`, `hodeproblem`, `hamiltonian`, and
`angular_momentum`.
"""
module PointVorticesLinear

using GeometricEquations: HODEProblem, IODEProblem, LODEProblem, ODEProblem,
                          PoissonODEProblem

export odeproblem, poissonodeproblem, hodeproblem,
       iodeproblem, iodeproblem_dg, lodeproblem_formal_lagrangian,
       poisson_matrix, hamiltonian, angular_momentum, ϑ₁, ϑ₂, ϑ₃, ϑ₄,
       compute_energy, compute_energy_error, compute_angular_momentum_error,
       compute_momentum_error, compute_one_form

const Δt = 0.01
const nt = 1000
const DEFAULT_TIMESPAN = (0.0, Δt*nt)
const DEFAULT_TIMESTEP = Δt

const γ₁ = 4.0
const γ₂ = 2.0
const d = 1.0
const q₀ = [γ₂*d/(γ₁+γ₂), 0.0, -γ₁*d/(γ₁+γ₂), 0.0]

# Default canonical Darboux coordinates Qᵢ = yᵢ, Pᵢ = Γᵢ xᵢ for the 2-vortex reference state.
const Q₀ = [q₀[2], q₀[4]]
const P₀ = [γ₁ * q₀[1], γ₂ * q₀[3]]

# The default 2-vortex circulations γ₁, γ₂ (and spacing d) are fixed structural constants of the
# default model instance, so default_parameters returns an empty NamedTuple. General N-vortex
# systems pass `parameters = (Γ = [...],)`.
default_parameters(::Type{T} = Float64) where {T} = NamedTuple()

_circulations(params::NamedTuple) = haskey(params, :Γ) ? params.Γ : (γ₁, γ₂)
_circulations(::Any) = (γ₁, γ₂)

_circ_eltype(Γ::AbstractVector) = float(eltype(Γ))
_circ_eltype(Γ::Tuple) = float(promote_type(map(typeof, Γ)...))

# Immutable snapshot wrapper so `poissonodeproblem` keeps its constant matrix `P`
# consistent with `parameters.Γ` even if the caller later mutates the input vector.
struct _FrozenCirculations{T, V <: AbstractVector{T}} <: AbstractVector{T}
    data::V
end
Base.size(c::_FrozenCirculations) = size(c.data)
Base.IndexStyle(::Type{_FrozenCirculations{T, V}}) where {T, V} = IndexStyle(V)
Base.@propagate_inbounds Base.getindex(c::_FrozenCirculations, i::Int) = c.data[i]

_freeze_circulations(Γ::Tuple) = Γ
_freeze_circulations(Γ::_FrozenCirculations) = Γ
_freeze_circulations(Γ::AbstractVector) = _FrozenCirculations(collect(Γ))

function _freeze_parameters(parameters::NamedTuple)
    haskey(parameters, :Γ) ? merge(parameters, (Γ = _freeze_circulations(parameters.Γ),)) :
    parameters
end
_freeze_parameters(parameters) = parameters

function _validate_circulations(Γ)
    N = length(Γ)
    N >= 2 ||
        throw(ArgumentError("point-vortex system requires at least 2 vortices, got $N"))
    for (i, γ) in pairs(Γ)
        (γ isa Real && isfinite(γ) && !iszero(γ)) ||
            throw(ArgumentError("circulation Γ[$i] must be finite and nonzero, got $γ"))
    end
    return N
end

@doc raw"""
    poisson_matrix(Γ)

Construct the constant ``2N \times 2N`` block-diagonal skew-symmetric Poisson structure matrix
``P`` for ``N \ge 2`` planar point vortices with nonzero finite circulations `Γ`:
each vortex ``i`` has the ``2 \times 2`` diagonal block
``\begin{pmatrix} 0 & -1/\Gamma_i \\ 1/\Gamma_i & 0 \end{pmatrix}``.
"""
function poisson_matrix(Γ)
    N = _validate_circulations(Γ)
    T = _circ_eltype(Γ)
    P = zeros(T, 2N, 2N)
    @inbounds for i in 1:N
        inv_γ = inv(T(Γ[i]))
        P[2i - 1, 2i] = -inv_γ
        P[2i, 2i - 1] = +inv_γ
    end
    return P
end

@noinline function _throw_length_mismatch(fname::AbstractString, got::Int, expected::Int, N::Int)
    throw(ArgumentError("$fname requires a vector of length $expected for $N vortices, got $got"))
end

@inline function _check_length(x, expected::Int, N::Int, fname::AbstractString)
    length(x) == expected || _throw_length_mismatch(fname, length(x), expected, N)
    nothing
end

function hamiltonian(t, q, params)
    Γ = _circulations(params)
    N = length(Γ)
    _check_length(q, 2N, N, "hamiltonian")
    Tc = _circ_eltype(Γ)
    T = promote_type(float(eltype(q)), Tc)
    s = zero(T)
    @inbounds for i in 1:(N - 1)
        Γᵢ = Tc(Γ[i])
        xᵢ = q[2i - 1]
        yᵢ = q[2i]
        for j in (i + 1):N
            Δx = xᵢ - q[2j - 1]
            Δy = yᵢ - q[2j]
            s += Γᵢ * Tc(Γ[j]) * log(Δx^2 + Δy^2)
        end
    end
    return s / 4 / π
end
# H depends only on q; provide the 4-arg method for (t, q, p, params) invariant contexts.
hamiltonian(t, q, p, params) = hamiltonian(t, q, params)

ϑ₁(q) = - γ₁ * q[2] / 2
ϑ₂(q) = + γ₁ * q[1] / 2
ϑ₃(q) = - γ₂ * q[4] / 2
ϑ₄(q) = + γ₂ * q[3] / 2

ϑ(q) = [ϑ₁(q), ϑ₂(q), ϑ₃(q), ϑ₄(q)]

function angular_momentum(t, q, params)
    Γ = _circulations(params)
    N = length(Γ)
    _check_length(q, 2N, N, "angular_momentum")
    T = promote_type(float(eltype(q)), _circ_eltype(Γ))
    s = zero(T)
    @inbounds for i in 1:N
        xᵢ = q[2i - 1]
        yᵢ = q[2i]
        s += Γ[i] * (xᵢ^2 + yᵢ^2)
    end
    return s / 2
end
# P depends only on q; provide the 4-arg method for (t, q, p, params) invariant contexts.
angular_momentum(t, q, p, params) = angular_momentum(t, q, params)

@noinline function _throw_two_vortex_only(fname::AbstractString)
    throw(ArgumentError("$fname only supports the default 2-vortex configuration (γ₁, γ₂) = ($γ₁, $γ₂); custom Γ parameters are not supported"))
end

@inline function _check_default_two_vortex(fname::AbstractString, parameters)
    parameters isa NamedTuple && haskey(parameters, :Γ) && _throw_two_vortex_only(fname)
    nothing
end

# Formal (phase-space) Lagrangian L = ϑ(q)·v - H(q) for the non-canonical system.
# Its Euler–Lagrange equations reproduce the linearised point-vortex dynamics.
function lagrangian(t, q, v, params)
    _check_default_two_vortex("lagrangian", params)
    _check_length(q, 4, 2, "lagrangian")
    _check_length(v, 4, 2, "lagrangian")
    ϑ₁(q) * v[1] + ϑ₂(q) * v[2] + ϑ₃(q) * v[3] + ϑ₄(q) * v[4] - hamiltonian(t, q, params)
end

dϑ1d1(t, q) = zero(eltype(q))
dϑ1d2(t, q) = - γ₁ / 2
dϑ1d3(t, q) = zero(eltype(q))
dϑ1d4(t, q) = zero(eltype(q))
dϑ2d1(t, q) = + γ₁ / 2
dϑ2d2(t, q) = zero(eltype(q))
dϑ2d3(t, q) = zero(eltype(q))
dϑ2d4(t, q) = zero(eltype(q))
dϑ3d1(t, q) = zero(eltype(q))
dϑ3d2(t, q) = zero(eltype(q))
dϑ3d3(t, q) = zero(eltype(q))
dϑ3d4(t, q) = - γ₂ / 2
dϑ4d1(t, q) = zero(eltype(q))
dϑ4d2(t, q) = zero(eltype(q))
dϑ4d3(t, q) = + γ₂ / 2
dϑ4d4(t, q) = zero(eltype(q))

function ϑ(p, t, q)
    p[1] = ϑ₁(q)
    p[2] = ϑ₂(q)
    p[3] = ϑ₃(q)
    p[4] = ϑ₄(q)
end

function ω(Ω, t, q)
    Ω[1, 1] = 0
    Ω[1, 2] = dϑ1d2(t, q) - dϑ2d1(t, q)
    Ω[1, 3] = dϑ1d3(t, q) - dϑ3d1(t, q)
    Ω[1, 4] = dϑ1d4(t, q) - dϑ4d1(t, q)

    Ω[2, 1] = dϑ2d1(t, q) - dϑ1d2(t, q)
    Ω[2, 2] = 0
    Ω[2, 3] = dϑ2d3(t, q) - dϑ3d2(t, q)
    Ω[2, 4] = dϑ2d4(t, q) - dϑ4d2(t, q)

    Ω[3, 1] = dϑ3d1(t, q) - dϑ1d3(t, q)
    Ω[3, 2] = dϑ3d2(t, q) - dϑ2d3(t, q)
    Ω[3, 3] = 0
    Ω[3, 4] = dϑ3d4(t, q) - dϑ4d3(t, q)

    Ω[4, 1] = dϑ4d1(t, q) - dϑ1d4(t, q)
    Ω[4, 2] = dϑ4d2(t, q) - dϑ2d4(t, q)
    Ω[4, 3] = dϑ4d3(t, q) - dϑ3d4(t, q)
    Ω[4, 4] = 0

    nothing
end

# LODE calls the symplectic matrix with an extra velocity slot; ω depends only on q.
ω(Ω, t, q, v, params) = ω(Ω, t, q)

f1(t, q, v) = + γ₁ * v[2] / 2
f2(t, q, v) = - γ₁ * v[1] / 2
f3(t, q, v) = + γ₂ * v[4] / 2
f4(t, q, v) = - γ₂ * v[3] / 2

dHd1(t, q) = + γ₁ * γ₂ * (q[1] - q[3]) / ((q[1] - q[3])^2 + (q[2] - q[4])^2) / (2π)
dHd2(t, q) = + γ₁ * γ₂ * (q[2] - q[4]) / ((q[1] - q[3])^2 + (q[2] - q[4])^2) / (2π)
dHd3(t, q) = - γ₁ * γ₂ * (q[1] - q[3]) / ((q[1] - q[3])^2 + (q[2] - q[4])^2) / (2π)
dHd4(t, q) = - γ₁ * γ₂ * (q[2] - q[4]) / ((q[1] - q[3])^2 + (q[2] - q[4])^2) / (2π)

function dH(g, t, q, params)
    Γ = _circulations(params)
    N = length(Γ)
    _check_length(g, 2N, N, "dH")
    _check_length(q, 2N, N, "dH")
    Tc = _circ_eltype(Γ)
    fill!(g, zero(eltype(g)))
    @inbounds for i in 1:(N - 1)
        Γᵢ = Tc(Γ[i])
        xᵢ = q[2i - 1]
        yᵢ = q[2i]
        for j in (i + 1):N
            Δx = xᵢ - q[2j - 1]
            Δy = yᵢ - q[2j]
            c = Γᵢ * Tc(Γ[j]) / (Δx^2 + Δy^2) / 2 / π
            cx = c * Δx
            cy = c * Δy
            g[2i - 1] += cx
            g[2i] += cy
            g[2j - 1] -= cx
            g[2j] -= cy
        end
    end
    nothing
end

function point_vortices_v(v, t, q, params)
    Γ = _circulations(params)
    N = length(Γ)
    _check_length(v, 2N, N, "point_vortices_v")
    _check_length(q, 2N, N, "point_vortices_v")
    fill!(v, zero(eltype(v)))
    @inbounds for i in 1:(N - 1)
        Γᵢ = Γ[i]
        xᵢ = q[2i - 1]
        yᵢ = q[2i]
        for j in (i + 1):N
            Γⱼ = Γ[j]
            Δx = xᵢ - q[2j - 1]
            Δy = yᵢ - q[2j]
            c = inv(Δx^2 + Δy^2) / 2 / π
            cx = c * Δx
            cy = c * Δy
            v[2i - 1] -= Γⱼ * cy
            v[2i] += Γⱼ * cx
            v[2j - 1] += Γᵢ * cy
            v[2j] -= Γᵢ * cx
        end
    end
    nothing
end

# The energy `h` and the angular momentum `p` are both conserved, so every formulation
# carries them and the generic `Diagnostics.plot_invariant_error(sol; invariant = :h/:p)`
# works out of the box.
const INVARIANTS = (h = hamiltonian, p = angular_momentum)

function odeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    Γ = _circulations(parameters)
    N = _validate_circulations(Γ)
    length(q₀) == 2N ||
        throw(ArgumentError("initial state q₀ has length $(length(q₀)), expected $(2N) for $N vortices"))
    ODEProblem(point_vortices_v, timespan, timestep, q₀;
        invariants = INVARIANTS, parameters = parameters)
end

@doc raw"""
    poissonodeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Constant-bracket Poisson ODE problem (`PoissonODEProblem`) for ``N \ge 2`` planar point vortices
with state ``z = (x_1, y_1, \dots, x_N, y_N)`` and equations ``\dot{z} = P \nabla H(z)``.

With default `parameters = NamedTuple()`, uses the two-vortex circulations ``(\gamma_1, \gamma_2)``.
For ``N`` vortices, pass `parameters = (Γ = [Γ₁, …, Γₙ],)` and an initial state `q₀` of length ``2N``.
"""
function poissonodeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    Γ = _circulations(parameters)
    N = _validate_circulations(Γ)
    length(q₀) == 2N ||
        throw(ArgumentError("initial state q₀ has length $(length(q₀)), expected $(2N) for $N vortices"))
    frozen_parameters = _freeze_parameters(parameters)
    P = poisson_matrix(_circulations(frozen_parameters))
    PoissonODEProblem(P, hamiltonian, timespan, timestep, q₀;
        ∇H = dH, v = point_vortices_v, invariants = INVARIANTS,
        parameters = frozen_parameters)
end

# Canonical Darboux coordinates Qᵢ = yᵢ, Pᵢ = Γᵢ xᵢ (valid for any nonzero signs of Γᵢ).
function canonical_hamiltonian(t, Q, P, params)
    Γ = _circulations(params)
    N = length(Γ)
    _check_length(Q, N, N, "canonical_hamiltonian")
    _check_length(P, N, N, "canonical_hamiltonian")
    Tc = _circ_eltype(Γ)
    T = promote_type(float(eltype(Q)), float(eltype(P)), Tc)
    s = zero(T)
    @inbounds for i in 1:(N - 1)
        Γᵢ = Tc(Γ[i])
        xᵢ = P[i] / Γᵢ
        yᵢ = Q[i]
        for j in (i + 1):N
            Γⱼ = Tc(Γ[j])
            Δx = xᵢ - P[j] / Γⱼ
            Δy = yᵢ - Q[j]
            s += Γᵢ * Γⱼ * log(Δx^2 + Δy^2)
        end
    end
    return s / 4 / π
end

function canonical_angular_momentum(t, Q, P, params)
    Γ = _circulations(params)
    N = length(Γ)
    _check_length(Q, N, N, "canonical_angular_momentum")
    _check_length(P, N, N, "canonical_angular_momentum")
    T = promote_type(float(eltype(Q)), float(eltype(P)), _circ_eltype(Γ))
    s = zero(T)
    @inbounds for i in 1:N
        Γᵢ = Γ[i]
        s += P[i]^2 / Γᵢ + Γᵢ * Q[i]^2
    end
    return s / 2
end

function canonical_v(v, t, Q, P, params)
    Γ = _circulations(params)
    N = length(Γ)
    _check_length(v, N, N, "canonical_v")
    _check_length(Q, N, N, "canonical_v")
    _check_length(P, N, N, "canonical_v")
    fill!(v, zero(eltype(v)))
    @inbounds for i in 1:(N - 1)
        Γᵢ = Γ[i]
        xᵢ = P[i] / Γᵢ
        yᵢ = Q[i]
        for j in (i + 1):N
            Γⱼ = Γ[j]
            Δx = xᵢ - P[j] / Γⱼ
            Δy = yᵢ - Q[j]
            c = Δx / (Δx^2 + Δy^2) / 2 / π
            v[i] += Γⱼ * c
            v[j] -= Γᵢ * c
        end
    end
    nothing
end

function canonical_f(f, t, Q, P, params)
    Γ = _circulations(params)
    N = length(Γ)
    _check_length(f, N, N, "canonical_f")
    _check_length(Q, N, N, "canonical_f")
    _check_length(P, N, N, "canonical_f")
    Tc = _circ_eltype(Γ)
    fill!(f, zero(eltype(f)))
    @inbounds for i in 1:(N - 1)
        Γᵢ = Tc(Γ[i])
        xᵢ = P[i] / Γᵢ
        yᵢ = Q[i]
        for j in (i + 1):N
            Γⱼ = Tc(Γ[j])
            Δx = xᵢ - P[j] / Γⱼ
            Δy = yᵢ - Q[j]
            c = Γᵢ * Γⱼ * Δy / (Δx^2 + Δy^2) / 2 / π
            f[i] -= c
            f[j] += c
        end
    end
    nothing
end

const CANONICAL_INVARIANTS = (h = canonical_hamiltonian, p = canonical_angular_momentum)

@doc raw"""
    hodeproblem(Q₀ = Q₀, P₀ = P₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Canonical Hamiltonian problem (`HODEProblem`) for ``N \ge 2`` planar point vortices in Darboux
coordinates ``Q_i = y_i``, ``P_i = \Gamma_i x_i``, which are valid for any nonzero signs of the
circulations ``\Gamma_i``. The canonical equations satisfy
``\dot{Q}_i = \partial H / \partial P_i = \dot{y}_i`` and
``\dot{P}_i = -\partial H / \partial Q_i = \Gamma_i \dot{x}_i``.
"""
function hodeproblem(Q₀ = Q₀, P₀ = P₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    Γ = _circulations(parameters)
    N = _validate_circulations(Γ)
    length(Q₀) == N && length(P₀) == N ||
        throw(ArgumentError("Darboux initial states (Q₀, P₀) have lengths ($(length(Q₀)), $(length(P₀))), expected ($N, $N) for $N vortices"))
    HODEProblem(canonical_v, canonical_f, canonical_hamiltonian,
        timespan, timestep, Q₀, P₀;
        invariants = CANONICAL_INVARIANTS, parameters = parameters)
end

function point_vortices_ϑ(p, t, q, v, params)
    p[1] = ϑ₁(q)
    p[2] = ϑ₂(q)
    p[3] = ϑ₃(q)
    p[4] = ϑ₄(q)
    nothing
end

function point_vortices_f(f, t, q, v, params)
    f[1] = f1(t, q, v) - dHd1(t, q)
    f[2] = f2(t, q, v) - dHd2(t, q)
    f[3] = f3(t, q, v) - dHd3(t, q)
    f[4] = f4(t, q, v) - dHd4(t, q)
    nothing
end

function point_vortices_g(g, t, q, λ, params)
    g[1] = f1(t, q, λ)
    g[2] = f2(t, q, λ)
    g[3] = f3(t, q, λ)
    g[4] = f4(t, q, λ)
    nothing
end

point_vortices_g(g, t, q, p, λ, params) = point_vortices_g(g, t, q, λ, params)
point_vortices_g(g, t, q, v, p, λ, params) = point_vortices_g(g, t, q, p, λ, params)

function point_vortices_v(v, t, q, p, params)
    point_vortices_v(v, t, q, params)
end

function iodeproblem(q₀ = q₀, p₀ = nothing; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    _check_default_two_vortex("iodeproblem", parameters)
    length(q₀) == 4 ||
        throw(ArgumentError("iodeproblem requires a length-4 initial state q₀ for the default 2-vortex system, got $(length(q₀))"))
    p₀_val = isnothing(p₀) ? ϑ(q₀) : p₀
    length(p₀_val) == 4 ||
        throw(ArgumentError("iodeproblem requires a length-4 initial momentum p₀ for the default 2-vortex system, got $(length(p₀_val))"))
    IODEProblem(point_vortices_ϑ, point_vortices_f,
        point_vortices_g, timespan, timestep, q₀, p₀_val;
        v̄ = point_vortices_v, invariants = INVARIANTS, parameters = parameters)
end

function iodeproblem_dg(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    _check_default_two_vortex("iodeproblem_dg", parameters)
    length(q₀) == 4 ||
        throw(ArgumentError("iodeproblem_dg requires a length-4 initial state q₀ for the default 2-vortex system, got $(length(q₀))"))
    IODEProblem(point_vortices_ϑ, point_vortices_f,
        point_vortices_g, timespan, timestep, q₀, q₀;
        v̄ = point_vortices_v, invariants = INVARIANTS, parameters = parameters)
end

function lodeproblem_formal_lagrangian(q₀ = q₀, p₀ = nothing; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    _check_default_two_vortex("lodeproblem_formal_lagrangian", parameters)
    length(q₀) == 4 ||
        throw(ArgumentError("lodeproblem_formal_lagrangian requires a length-4 initial state q₀ for the default 2-vortex system, got $(length(q₀))"))
    p₀_val = isnothing(p₀) ? ϑ(q₀) : p₀
    length(p₀_val) == 4 ||
        throw(ArgumentError("lodeproblem_formal_lagrangian requires a length-4 initial momentum p₀ for the default 2-vortex system, got $(length(p₀_val))"))
    LODEProblem(point_vortices_ϑ, point_vortices_f, point_vortices_g, ω, lagrangian,
        timespan, timestep, q₀, p₀_val;
        v̄ = point_vortices_v, invariants = INVARIANTS, parameters = parameters)
end

function compute_energy(t, q, params)
    h = zeros(q.nt+1)
    for i in 1:(q.nt + 1)
        h[i] = hamiltonian(t.t[i], q.d[:, i], params)
    end
    return h
end

function compute_energy_error(t, q, params)
    h = zeros(q.nt+1)
    for i in 1:(q.nt + 1)
        h[i] = hamiltonian(t.t[i], q.d[:, i], params)
    end
    return (h .- h[1]) / h[1]
end

function compute_angular_momentum_error(t, q, params)
    P = zeros(q.nt+1)
    for i in 1:(q.nt + 1)
        P[i] = angular_momentum(t.t[i], q.d[:, i], params)
    end
    return (P .- P[1]) / P[1]
end

function compute_momentum_error(t, q, p)
    p1_error = zeros(q.nt+1)
    p2_error = zeros(q.nt+1)
    p3_error = zeros(q.nt+1)
    p4_error = zeros(q.nt+1)

    for i in 1:(q.nt + 1)
        p1_error[i] = p.d[1, i] - ϑ₁(q.d[:, i])
        p2_error[i] = p.d[2, i] - ϑ₂(q.d[:, i])
        p3_error[i] = p.d[3, i] - ϑ₃(q.d[:, i])
        p4_error[i] = p.d[4, i] - ϑ₄(q.d[:, i])
    end

    (p1_error, p2_error, p3_error, p4_error)
end

function compute_one_form(t, q)
    p1 = zeros(q.nt+1)
    p2 = zeros(q.nt+1)
    p3 = zeros(q.nt+1)
    p4 = zeros(q.nt+1)

    for i in 1:(q.nt + 1)
        p1[i] = ϑ₁(q.d[:, i])
        p2[i] = ϑ₂(q.d[:, i])
        p3[i] = ϑ₃(q.d[:, i])
        p4[i] = ϑ₄(q.d[:, i])
    end

    (p1, p2, p3, p4)
end

export plot_solution, plot_phase_portrait, plot_traces

# Problem-specific plots. The methods are implemented in the `PointVorticesPlots`
# extension, which is loaded together with `Makie`/`CairoMakie`.
function plot_solution end
function plot_phase_portrait end
function plot_traces end

end
