@doc raw"""
# Fermi–Pasta–Ulam Problem

Stiff alternating harmonic–quartic spring chain of Hairer, Lubich, and Wanner
[hairer2006geometric](@cite) (Chapter I.5.1). A chain of ``2m`` unit-mass particles with fixed
endpoints ``q_0 = q_{2m+1} = 0`` is coupled alternately by ``m`` stiff harmonic springs of
frequency ``\omega`` and ``m + 1`` soft nonlinear quartic springs.

In the scaled coordinates
```math
x_i = \frac{q_{2i} + q_{2i-1}}{\sqrt{2}} , \qquad
y_i = \frac{q_{2i} - q_{2i-1}}{\sqrt{2}} \qquad (i = 1, \dots, m)
```
with conjugate momenta ``(u, v) = (\dot{x}, \dot{y})``, stacked as
``q = (x_1, \dots, x_m, y_1, \dots, y_m)^\top \in \mathbb{R}^{2m}`` and
``p = (u_1, \dots, u_m, v_1, \dots, v_m)^\top \in \mathbb{R}^{2m}``, the Hamiltonian is
```math
H(x, y, u, v) = \frac{1}{2} \sum_{i=1}^{m} \bigl(u_i^2 + v_i^2\bigr)
              + \frac{\omega^2}{2} \sum_{i=1}^{m} y_i^2
              + \frac{1}{4} \left[
                    (x_1 - y_1)^4
                    + \sum_{i=1}^{m-1} (x_{i+1} - y_{i+1} - x_i - y_i)^4
                    + (x_m + y_m)^4
                \right] .
```
The corresponding regular Lagrangian is
``L(q, \dot{q}) = \frac{1}{2} \|\dot{q}\|^2 - V(q)``.

In addition to exact conservation of total energy ``H``, the total stiff harmonic energy
```math
I(q, p) = \sum_{i=1}^{m} I_i(q, p) , \qquad
I_i(q, p) = \frac{1}{2} \bigl(v_i^2 + \omega^2 y_i^2\bigr) ,
```
is an adiabatic invariant over exponentially long times while individual spring energies ``I_i``
exchange energy on the slow timescale ``O(\omega)``.

System parameters:
* `ω`: stiff harmonic spring frequency (default `50.0`)

Default configuration: ``m = 3`` stiff springs (6 degrees of freedom), ``\omega = 50``, and
initial condition ``x_1(0) = 1``, ``u_1(0) = 1``, ``y_1(0) = \omega^{-1}``, ``v_1(0) = 1`` with
all remaining components zero.
"""
module FermiPastaUlam

using GeometricEquations: HODEEnsemble, HODEProblem, LODEProblem, ODEProblem
using Parameters: @unpack

export hamiltonian, lagrangian, potential
export stiff_energy, stiff_energies, total_stiff_energy
export initial_condition
export hodeproblem, hodeensemble, lodeproblem, odeproblem
export default_parameters

const DEFAULT_M = 3
const DEFAULT_TIMESPAN = (0.0, 200.0)
const DEFAULT_TIMESTEP = 0.01

"""
    default_parameters(::Type{T} = Float64)

Default parameters `(ω = T(50.0),)` for the Fermi–Pasta–Ulam chain with element type `T`.
"""
default_parameters(::Type{T} = Float64) where {T} = (ω = T(50.0),)

@noinline function _throw_even_length(fname::AbstractString, n::Int)
    throw(ArgumentError("$fname requires an even-length vector of length >= 2, got $n"))
end

@noinline function _throw_qp_mismatch(fname::AbstractString, nq::Int, np::Int)
    throw(ArgumentError("$fname requires equal even-length vectors of length >= 2, got ($nq, $np)"))
end

@noinline function _throw_z_length(fname::AbstractString, n::Int)
    throw(ArgumentError("$fname requires a state vector of length divisible by 4 (>= 4), got $n"))
end

@noinline function _throw_omega_size(sz, n::Int)
    throw(ArgumentError("fpu_ω! requires a ($(2n), $(2n)) matrix Ω for length(q) = $n, got $sz"))
end

function _validate_parameters(params)
    @unpack ω = params
    (isfinite(ω) && ω > 0) ||
        throw(ArgumentError("stiff frequency ω must be finite and positive, got $ω"))
    nothing
end

function _check_q_dim(q, fname::AbstractString)
    n = length(q)
    (iseven(n) && n >= 2) || _throw_even_length(fname, n)
    return n ÷ 2
end

function _check_qp_dims(q, p, fname::AbstractString)
    nq = length(q)
    np = length(p)
    (nq == np && iseven(nq) && nq >= 2) || _throw_qp_mismatch(fname, nq, np)
    return nq ÷ 2
end

function _check_z_dim(z, fname::AbstractString)
    n = length(z)
    (n >= 4 && rem(n, 4) == 0) || _throw_z_length(fname, n)
    return n ÷ 4
end

"""
    initial_condition(m::Int = DEFAULT_M, ω::Real = 50.0; T::Type = Float64)

Default Hairer–Lubich–Wanner initial condition `(q₀, p₀)` for `m >= 1` stiff springs with
frequency `ω`: ``x_1(0) = 1``, ``y_1(0) = \\omega^{-1}``, ``u_1(0) = 1``, ``v_1(0) = 1``, and
all other entries zero.
"""
function initial_condition(m::Int = DEFAULT_M, ω::Real = 50.0; T::Type = Float64)
    m >= 1 || throw(ArgumentError("number of stiff springs m must be >= 1, got $m"))
    (isfinite(ω) && ω > 0) ||
        throw(ArgumentError("stiff frequency ω must be finite and positive, got $ω"))
    q = zeros(T, 2m)
    p = zeros(T, 2m)
    q[1] = one(T)
    q[m + 1] = inv(T(ω))
    p[1] = one(T)
    p[m + 1] = one(T)
    return q, p
end

const q₀, p₀ = initial_condition(DEFAULT_M, 50.0)
const z₀ = vcat(q₀, p₀)

@doc raw"""
    potential(q, params)

Potential energy of the Fermi–Pasta–Ulam chain,
```math
V(x, y) = \frac{\omega^2}{2} \sum_{i=1}^{m} y_i^2
        + \frac{1}{4} \left[
              (x_1 - y_1)^4
              + \sum_{i=1}^{m-1} (x_{i+1} - y_{i+1} - x_i - y_i)^4
              + (x_m + y_m)^4
          \right] .
```
"""
function potential(q::AbstractVector, params)
    m = _check_q_dim(q, "potential")
    @unpack ω = params
    T_acc = promote_type(eltype(q), typeof(ω))
    harm = zero(T_acc)
    @inbounds for i in 1:m
        yi = q[m + i]
        harm += yi * yi
    end
    @inbounds begin
        s0 = q[1] - q[m + 1]
        quart = (s0 * s0)^2
        for i in 1:(m - 1)
            si = q[i + 1] - q[m + i + 1] - q[i] - q[m + i]
            quart += (si * si)^2
        end
        sm = q[m] + q[2m]
        quart += (sm * sm)^2
    end
    return (ω * ω) * harm / 2 + quart / 4
end

@doc raw"""
    ∇V!(dV, q, params)

In-place gradient ``\nabla_q V(q)`` of the Fermi–Pasta–Ulam potential. Zero allocations.
"""
function ∇V!(dV, q, params)
    m = _check_q_dim(q, "∇V!")
    length(dV) == 2m || _throw_qp_mismatch("∇V!", length(dV), 2m)
    @unpack ω = params
    ω² = ω * ω
    @inbounds begin
        for i in 1:m
            dV[i] = zero(eltype(dV))
            dV[m + i] = ω² * q[m + i]
        end
        s0 = q[1] - q[m + 1]
        c0 = s0 * s0 * s0
        dV[1] += c0
        dV[m + 1] -= c0
        for i in 1:(m - 1)
            si = q[i + 1] - q[m + i + 1] - q[i] - q[m + i]
            ci = si * si * si
            dV[i + 1] += ci
            dV[m + i + 1] -= ci
            dV[i] -= ci
            dV[m + i] -= ci
        end
        sm = q[m] + q[2m]
        cm = sm * sm * sm
        dV[m] += cm
        dV[2m] += cm
    end
    nothing
end

@doc raw"""
    hamiltonian(t, q, p, params)
    hamiltonian(t, z, params)

Total Hamiltonian ``H(q, p) = \frac{1}{2}\|p\|^2 + V(q)`` of the Fermi–Pasta–Ulam chain.
The three-argument form takes the stacked phase-space state ``z = [q; p] \in \mathbb{R}^{4m}``.
"""
function hamiltonian(t, q, p, params)
    _check_qp_dims(q, p, "hamiltonian")
    T_acc = promote_type(eltype(p), eltype(q))
    kin = zero(T_acc)
    @inbounds for i in eachindex(p)
        kin += p[i] * p[i]
    end
    return kin / 2 + potential(q, params)
end

function hamiltonian(t, z, params)
    m = _check_z_dim(z, "hamiltonian")
    d = 2m
    q = @view z[1:d]
    p = @view z[(d + 1):(2d)]
    return hamiltonian(t, q, p, params)
end

@doc raw"""
    lagrangian(t, q, q̇, params)

Regular Lagrangian ``L(q, \dot{q}) = \frac{1}{2}\|\dot{q}\|^2 - V(q)`` of the Fermi–Pasta–Ulam
chain.
"""
function lagrangian(t, q, q̇, params)
    _check_qp_dims(q, q̇, "lagrangian")
    T_acc = promote_type(eltype(q̇), eltype(q))
    kin = zero(T_acc)
    @inbounds for i in eachindex(q̇)
        kin += q̇[i] * q̇[i]
    end
    return kin / 2 - potential(q, params)
end

@doc raw"""
    stiff_energy(t, q, p, params, i::Int)
    stiff_energy(t, z, params, i::Int)

Oscillatory energy ``I_i = \frac{1}{2}(v_i^2 + \omega^2 y_i^2)`` of stiff harmonic spring
``i \in \{1, \dots, m\}``.
"""
function stiff_energy(t, q, p, params, i::Int)
    m = _check_qp_dims(q, p, "stiff_energy")
    (1 <= i <= m) ||
        throw(ArgumentError("stiff spring index i must satisfy 1 <= i <= $m, got $i"))
    @unpack ω = params
    @inbounds yi = q[m + i]
    @inbounds vi = p[m + i]
    return (vi * vi + (ω * yi)^2) / 2
end

function stiff_energy(t, z, params, i::Int)
    m = _check_z_dim(z, "stiff_energy")
    d = 2m
    q = @view z[1:d]
    p = @view z[(d + 1):(2d)]
    return stiff_energy(t, q, p, params, i)
end

@doc raw"""
    stiff_energies(t, q, p, params)
    stiff_energies(t, z, params)

Vector ``[I_1, \dots, I_m]`` of individual stiff harmonic spring energies
``I_i = \frac{1}{2}(v_i^2 + \omega^2 y_i^2)``.
"""
function stiff_energies(t, q, p, params)
    m = _check_qp_dims(q, p, "stiff_energies")
    @unpack ω = params
    T_out = typeof(stiff_energy(t, q, p, params, 1))
    E = Vector{T_out}(undef, m)
    @inbounds for i in 1:m
        yi = q[m + i]
        vi = p[m + i]
        E[i] = (vi * vi + (ω * yi)^2) / 2
    end
    return E
end

function stiff_energies(t, z, params)
    m = _check_z_dim(z, "stiff_energies")
    d = 2m
    q = @view z[1:d]
    p = @view z[(d + 1):(2d)]
    return stiff_energies(t, q, p, params)
end

@doc raw"""
    total_stiff_energy(t, q, p, params)
    total_stiff_energy(t, z, params)

Total oscillatory energy ``I = \sum_{i=1}^{m} \frac{1}{2}(v_i^2 + \omega^2 y_i^2)``, which is an
adiabatic invariant of the Fermi–Pasta–Ulam chain.
"""
function total_stiff_energy(t, q, p, params)
    m = _check_qp_dims(q, p, "total_stiff_energy")
    @unpack ω = params
    T_acc = promote_type(eltype(q), eltype(p), typeof(ω))
    s = zero(T_acc)
    @inbounds for i in 1:m
        yi = q[m + i]
        vi = p[m + i]
        s += vi * vi + (ω * yi)^2
    end
    return s / 2
end

function total_stiff_energy(t, z, params)
    m = _check_z_dim(z, "total_stiff_energy")
    d = 2m
    q = @view z[1:d]
    p = @view z[(d + 1):(2d)]
    return total_stiff_energy(t, q, p, params)
end

# -------------------------------------------------------------------------------------------------
# Hand-written zero-allocation vector fields
# -------------------------------------------------------------------------------------------------

function fpu_v(v, t, q, p, params)
    @inbounds for i in eachindex(v, p)
        v[i] = p[i]
    end
    nothing
end

function fpu_f(f, t, q, w, params)
    ∇V!(f, q, params)
    @inbounds for i in eachindex(f)
        f[i] = -f[i]
    end
    nothing
end

function fpu_ϑ(Θ, t, q, w, params)
    @inbounds for i in eachindex(Θ, w)
        Θ[i] = w[i]
    end
    nothing
end

function fpu_g(g, t, q, λ, params)
    @inbounds for i in eachindex(g, λ)
        g[i] = λ[i]
    end
    nothing
end

fpu_g(g, t, q, w, λ, params) = fpu_g(g, t, q, λ, params)

function fpu_ω!(Ω, t, q, params)
    n = length(q)
    size(Ω) == (2n, 2n) || _throw_omega_size(size(Ω), n)
    fill!(Ω, zero(eltype(Ω)))
    one_T = one(eltype(Ω))
    @inbounds for i in 1:n
        Ω[i, n + i] = -one_T
        Ω[n + i, i] = one_T
    end
    nothing
end

fpu_ω!(Ω, t, q, w, params) = fpu_ω!(Ω, t, q, params)

function fpu_ode_v(v, t, z, params)
    m = _check_z_dim(z, "fpu_ode_v")
    d = 2m
    length(v) == 2d ||
        throw(ArgumentError("fpu_ode_v requires equal-length output and state vectors, got ($(length(v)), $(2d))"))
    @inbounds for i in 1:d
        v[i] = z[d + i]
    end
    qv = @view z[1:d]
    fv = @view v[(d + 1):(2d)]
    fpu_f(fv, t, qv, qv, params)
    nothing
end

const INVARIANTS = (h = hamiltonian,)

function _sample_dim(q::AbstractVector{<:Number})
    n = length(q)
    (iseven(n) && n >= 2) || _throw_even_length("hodeensemble", n)
    return n
end

function _sample_dim(q::AbstractVector{<:AbstractVector})
    isempty(q) && throw(ArgumentError("hodeensemble requires at least one q₀ sample"))
    n = length(q[begin])
    (iseven(n) && n >= 2) || _throw_even_length("hodeensemble", n)
    return n
end

function _check_ensemble_dims(q₀, p₀)
    d = _sample_dim(q₀)
    if q₀ isa AbstractVector{<:AbstractVector}
        for (i, q) in pairs(q₀)
            length(q) == d ||
                throw(ArgumentError("q₀ sample $i has length $(length(q)), expected $d"))
        end
    end
    if p₀ isa AbstractVector{<:AbstractVector}
        isempty(p₀) && throw(ArgumentError("hodeensemble requires at least one p₀ sample"))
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

function _validate_ensemble_parameters(parameters)
    if parameters isa AbstractVector
        isempty(parameters) &&
            throw(ArgumentError("hodeensemble requires at least one parameter set"))
        foreach(_validate_parameters, parameters)
    else
        _validate_parameters(parameters)
    end
    nothing
end

"""
    hodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Canonical Hamiltonian problem (`HODEProblem`) for the Fermi–Pasta–Ulam chain of ``2m`` particles
in scaled coordinates ``q = [x; y]``, ``p = [u; v]``.
"""
function hodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    _check_qp_dims(q₀, p₀, "hodeproblem")
    _validate_parameters(parameters)
    HODEProblem(fpu_v, fpu_f, hamiltonian, timespan, timestep, q₀, p₀;
        invariants = INVARIANTS, parameters = parameters)
end

"""
    hodeensemble(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Hamiltonian ensemble (`HODEEnsemble`) for the Fermi–Pasta–Ulam chain with varying initial
conditions and/or parameters.
"""
function hodeensemble(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    _check_ensemble_dims(q₀, p₀)
    _validate_ensemble_parameters(parameters)
    HODEEnsemble(fpu_v, fpu_f, hamiltonian, timespan, timestep, q₀, p₀;
        invariants = INVARIANTS, parameters = parameters)
end

"""
    lodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Regular Lagrangian problem (`LODEProblem`) for the Fermi–Pasta–Ulam chain.
"""
function lodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    _check_qp_dims(q₀, p₀, "lodeproblem")
    _validate_parameters(parameters)
    LODEProblem(fpu_ϑ, fpu_f, fpu_g, fpu_ω!, lagrangian, timespan, timestep, q₀, p₀;
        v̄ = fpu_v, invariants = INVARIANTS, parameters = parameters)
end

"""
    odeproblem(z₀ = z₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

First-order ODE problem (`ODEProblem`) for the Fermi–Pasta–Ulam chain on the stacked phase-space
state ``z = [q; p] \\in \\mathbb{R}^{4m}``.
"""
function odeproblem(z₀ = z₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    _check_z_dim(z₀, "odeproblem")
    _validate_parameters(parameters)
    ODEProblem(fpu_ode_v, timespan, timestep, z₀;
        invariants = INVARIANTS, parameters = parameters)
end

end
