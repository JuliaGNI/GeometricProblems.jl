@doc raw"""
# Uncoupled Nonlinear Oscillator

Two-degree-of-freedom uncoupled nonlinear cosine oscillator with canonical Hamiltonian
```math
H(q, p) = \frac{1}{2}\bigl(p_1^2 + p_2^2\bigr) + \omega_1 \cos(q_1) + \omega_2 \cos(q_2)
```
and equations of motion
```math
\dot{q}_i = p_i , \qquad \dot{p}_i = \omega_i \sin(q_i) , \qquad i = 1, 2 .
```

Because the two degrees of freedom do not couple, the total energy ``H = H_1 + H_2`` and each
individual mode energy
```math
H_i(q, p) = \frac{1}{2} p_i^2 + \omega_i \cos(q_i) , \qquad i = 1, 2 ,
```
are exact invariants of the flow.

System parameters:
* `ω₁`: cosine potential amplitude of mode 1 (default `1.0`)
* `ω₂`: cosine potential amplitude of mode 2 (default `1.0`)
"""
module UncoupledNonlinearOscillator

using GeometricEquations: HODEProblem, ODEProblem
using Parameters: @unpack

export hamiltonian, hamiltonian₁, hamiltonian₂
export hodeproblem, odeproblem
export default_parameters

const DEFAULT_TIMESPAN = (0.0, 20.0)
const DEFAULT_TIMESTEP = 0.01

const q₀ = [1.0, 0.5]
const p₀ = [0.0, 0.0]
const z₀ = vcat(q₀, p₀)

default_parameters(::Type{T} = Float64) where {T} = (ω₁ = T(1.0), ω₂ = T(1.0))

@doc raw"""
    hamiltonian₁(t, q, p, params)
    hamiltonian₁(t, z, params)

First-mode energy ``H_1(q, p) = \frac{1}{2} p_1^2 + \omega_1 \cos(q_1)``.
The three-argument form takes the stacked state ``z = [q_1, q_2, p_1, p_2]``.
"""
function hamiltonian₁(t, q, p, params)
    @unpack ω₁ = params
    return p[1]^2 / 2 + ω₁ * cos(q[1])
end

function hamiltonian₁(t, z, params)
    @unpack ω₁ = params
    return z[3]^2 / 2 + ω₁ * cos(z[1])
end

@doc raw"""
    hamiltonian₂(t, q, p, params)
    hamiltonian₂(t, z, params)

Second-mode energy ``H_2(q, p) = \frac{1}{2} p_2^2 + \omega_2 \cos(q_2)``.
The three-argument form takes the stacked state ``z = [q_1, q_2, p_1, p_2]``.
"""
function hamiltonian₂(t, q, p, params)
    @unpack ω₂ = params
    return p[2]^2 / 2 + ω₂ * cos(q[2])
end

function hamiltonian₂(t, z, params)
    @unpack ω₂ = params
    return z[4]^2 / 2 + ω₂ * cos(z[2])
end

@doc raw"""
    hamiltonian(t, q, p, params)
    hamiltonian(t, z, params)

Total Hamiltonian of the uncoupled nonlinear oscillator,
```math
H(q, p) = \frac{1}{2}\bigl(p_1^2 + p_2^2\bigr) + \omega_1 \cos(q_1) + \omega_2 \cos(q_2) .
```
The three-argument form takes the stacked state ``z = [q_1, q_2, p_1, p_2]``.
"""
function hamiltonian(t, q, p, params)
    return hamiltonian₁(t, q, p, params) + hamiltonian₂(t, q, p, params)
end

function hamiltonian(t, z, params)
    return hamiltonian₁(t, z, params) + hamiltonian₂(t, z, params)
end

@noinline function _throw_length_mismatch(fname::AbstractString, got::Int, expected::Int)
    throw(ArgumentError("$fname requires a vector of length $expected, got $got"))
end

@inline function _check_length(x, expected::Int, fname::AbstractString)
    length(x) == expected || _throw_length_mismatch(fname, length(x), expected)
    nothing
end

function oscillator_v(v, t, q, p, params)
    _check_length(v, 2, "oscillator_v")
    _check_length(p, 2, "oscillator_v")
    @inbounds begin
        v[1] = p[1]
        v[2] = p[2]
    end
    nothing
end

function oscillator_f(f, t, q, p, params)
    @unpack ω₁, ω₂ = params
    _check_length(f, 2, "oscillator_f")
    _check_length(q, 2, "oscillator_f")
    @inbounds begin
        f[1] = ω₁ * sin(q[1])
        f[2] = ω₂ * sin(q[2])
    end
    nothing
end

function oscillator_ode_v(v, t, z, params)
    @unpack ω₁, ω₂ = params
    _check_length(v, 4, "oscillator_ode_v")
    _check_length(z, 4, "oscillator_ode_v")
    @inbounds begin
        q₁ = z[1]
        q₂ = z[2]
        p₁ = z[3]
        p₂ = z[4]
        v[1] = p₁
        v[2] = p₂
        v[3] = ω₁ * sin(q₁)
        v[4] = ω₂ * sin(q₂)
    end
    nothing
end

const INVARIANTS = (h = hamiltonian, h₁ = hamiltonian₁, h₂ = hamiltonian₂)

"""
    hodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

Canonical Hamiltonian problem (`HODEProblem`) for the two-degree-of-freedom uncoupled nonlinear
oscillator.
"""
function hodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    length(q₀) == 2 && length(p₀) == 2 ||
        throw(ArgumentError("hodeproblem requires length-2 vectors q₀ and p₀, got ($(length(q₀)), $(length(p₀)))"))
    HODEProblem(oscillator_v, oscillator_f, hamiltonian, timespan, timestep, q₀, p₀;
        invariants = INVARIANTS, parameters = parameters)
end

"""
    odeproblem(z₀ = z₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP, parameters = default_parameters())

First-order ODE problem (`ODEProblem`) for the two-degree-of-freedom uncoupled nonlinear
oscillator on the stacked state ``z = [q_1, q_2, p_1, p_2]``.
"""
function odeproblem(z₀ = z₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    length(z₀) == 4 ||
        throw(ArgumentError("odeproblem requires a length-4 state vector z₀, got length $(length(z₀))"))
    ODEProblem(oscillator_ode_v, timespan, timestep, z₀;
        invariants = INVARIANTS, parameters = parameters)
end

end
