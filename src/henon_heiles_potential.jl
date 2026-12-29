@doc raw"""
    HenonHeilesPotential

Two-degree-of-freedom Hénon–Heiles Hamiltonian system modeling stellar motion in an axisymmetric
galactic potential, with Hamiltonian
```math
H(q, p) = \frac{1}{2}\bigl(p_1^2 + p_2^2\bigr)
        + \frac{1}{2}\bigl(q_1^2 + q_2^2\bigr)
        + \lambda \left(q_1^2 q_2 - \frac{1}{3} q_2^3\right)
```
and regular Lagrangian
```math
L(q, \dot{q}) = \frac{1}{2}\bigl(\dot{q}_1^2 + \dot{q}_2^2\bigr)
              - \frac{1}{2}\bigl(q_1^2 + q_2^2\bigr)
              - \lambda \left(q_1^2 q_2 - \frac{1}{3} q_2^3\right) .
```

System parameters:
* `λ`: nonlinear coupling strength (default `1.0`)
"""
module HenonHeilesPotential

using EulerLagrange
using LinearAlgebra
using Parameters

export hamiltonian, lagrangian
export hodeproblem, lodeproblem

default_parameters(::Type{T} = Float64) where {T} = (
    λ = T(1.0),
)

const p₀ = [0.3, 0.3]
const q₀ = [0.2, 0.2]
const x₀ = vcat(q₀, p₀)

const DEFAULT_TIMESTEP = 0.1
const DEFAULT_TIMESPAN = (0.0, 10.0)

function hamiltonian(t, q, p, params)
    @unpack λ, = params
    0.5 * (p[1]^2 + p[2]^2) + 0.5 * (q[1]^2 + q[2]^2) + λ * (q[1]^2 * q[2] - q[2]^3 / 3)
end

function lagrangian(t, q, v, params)
    @unpack λ, = params
    0.5 * (v[1]^2 + v[2]^2) - 0.5 * (q[1]^2 + q[2]^2) - λ * (q[1]^2 * q[2] - q[2]^3 / 3)
end

θ̇₁(t, q, p, params) = p[1]
θ̇₂(t, q, p, params) = p[2]

function θ̇(v, t, q, p, params)
    v[1] = θ̇₁(t, q, p, params)
    v[2] = θ̇₂(t, q, p, params)
    nothing
end

function hamiltonian_system(parameters::NamedTuple)
    t, q, p = hamiltonian_variables(2)
    sparams = symbolize(parameters)
    HamiltonianSystem(hamiltonian(t, q, p, sparams), t, q, p, sparams; nanmath = true)
end

function lagrangian_system(parameters::NamedTuple)
    t, x, v = lagrangian_variables(2)
    sparams = symbolize(parameters)
    LagrangianSystem(lagrangian(t, x, v, sparams), t, x, v, sparams; nanmath = true)
end

function hodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    HODEProblem(
        hamiltonian_system(parameters), timespan, timestep, q₀, p₀; parameters = parameters)
end

function lodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    LODEProblem(lagrangian_system(parameters), timespan,
        timestep, q₀, p₀; v̄ = θ̇, parameters = parameters)
end

end
