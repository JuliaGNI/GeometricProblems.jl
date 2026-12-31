@doc raw"""
# Hénon–Heiles System with Position-Dependent Mass

Two-degree-of-freedom Hamiltonian system with the Hénon–Heiles potential of
[henon1964applicability](@cite) and a kinetic energy whose inverse mass grows with the distance
from the origin,
```math
H(q, p) = \frac{1}{2} \bigl(1 + \kappa |q|^2\bigr) |p|^2 + V(q) , \qquad
V(q) = \frac{1}{2} |q|^2 + \lambda \left(q_1^2 q_2 - \frac{1}{3} q_2^3\right) .
```
Hamilton's equations read
```math
\dot{q} = \bigl(1 + \kappa |q|^2\bigr) p , \qquad
\dot{p} = - \kappa |p|^2 q - \nabla V(q) .
```
For ``\kappa \neq 0`` the Hamiltonian is not separable, so the explicit splitting methods for
separable Hamiltonians do not apply. Since ``\dot{q}`` is linear in ``p``, the system has the
regular Lagrangian
```math
L(q, \dot{q}) = \frac{|\dot{q}|^2}{2 (1 + \kappa |q|^2)} - V(q) ,
```
with ``p = \dot{q} / (1 + \kappa |q|^2)``. For ``\kappa = 0`` the system is the Hénon–Heiles
system of `HenonHeilesPotential`.

The default initial condition ``(q_0, p_0) = ((0, 0.1), (0.4, 0.2))`` has the energy
``H \approx 0.1057``, below the escape energy ``1/(6 \lambda^2) = 1/6`` of ``V``. Since the
kinetic energy is nonnegative for ``\kappa \geq 0``, the orbit stays in the bounded component of
``V(q) \leq H`` around the origin.

System parameters:
* `λ`: strength of the cubic part of the potential (default `1.0`)
* `κ`: coefficient of the position-dependent inverse mass (default `1.0`)
"""
module HenonHeilesVariableMass

using GeometricEquations: HODEProblem, LODEProblem, ODEProblem
using Parameters: @unpack

export hamiltonian, lagrangian, potential
export odeproblem, hodeproblem, lodeproblem
export default_parameters

const DEFAULT_TIMESPAN = (0.0, 100.0)
const DEFAULT_TIMESTEP = 0.1

const q₀ = [0.0, 0.1]
const p₀ = [0.4, 0.2]
const x₀ = vcat(q₀, p₀)

"""
    default_parameters(::Type{T} = Float64)

Default parameters `(λ = T(1.0), κ = T(1.0))`.
"""
default_parameters(::Type{T} = Float64) where {T} = (λ = T(1.0), κ = T(1.0))

inverse_mass(q, κ) = 1 + κ * (q[1]^2 + q[2]^2)

function potential(q, params)
    @unpack λ = params
    (q[1]^2 + q[2]^2) / 2 + λ * (q[1]^2 * q[2] - q[2]^3 / 3)
end

function hamiltonian(t, q, p, params)
    @unpack κ = params
    inverse_mass(q, κ) * (p[1]^2 + p[2]^2) / 2 + potential(q, params)
end

hamiltonian(t, x, params) = hamiltonian(t, view(x, 1:2), view(x, 3:4), params)

function lagrangian(t, q, v, params)
    @unpack κ = params
    (v[1]^2 + v[2]^2) / (2 * inverse_mass(q, κ)) - potential(q, params)
end

function ∇V(q, params)
    @unpack λ = params
    (q[1] + 2λ * q[1] * q[2], q[2] + λ * (q[1]^2 - q[2]^2))
end

function hhvm_v(v, t, q, p, params)
    μ = inverse_mass(q, params.κ)
    v[1] = μ * p[1]
    v[2] = μ * p[2]
    nothing
end

function hhvm_f(f, t, q, p, params)
    @unpack κ = params
    g = ∇V(q, params)
    p² = p[1]^2 + p[2]^2
    f[1] = -κ * p² * q[1] - g[1]
    f[2] = -κ * p² * q[2] - g[2]
    nothing
end

function hhvm_ode_v(v, t, x, params)
    hhvm_v(view(v, 1:2), t, view(x, 1:2), view(x, 3:4), params)
    hhvm_f(view(v, 3:4), t, view(x, 1:2), view(x, 3:4), params)
    nothing
end

function hhvm_ϑ(p, t, q, v, params)
    μ = inverse_mass(q, params.κ)
    p[1] = v[1] / μ
    p[2] = v[2] / μ
    nothing
end

function hhvm_lf(f, t, q, v, params)
    @unpack κ = params
    μ = inverse_mass(q, κ)
    g = ∇V(q, params)
    v² = v[1]^2 + v[2]^2
    f[1] = -κ * v² * q[1] / μ^2 - g[1]
    f[2] = -κ * v² * q[2] / μ^2 - g[2]
    nothing
end

function hhvm_g(g, t, q, v, λ, params)
    μ = inverse_mass(q, params.κ)
    g[1] = λ[1] / μ
    g[2] = λ[2] / μ
    nothing
end

# The two-form dϑ on (q, q̇) in the convention of EulerLagrange's `LagrangianSystem`,
# [N − Nᵀ  −Mᵀ; M  0] with Nᵢⱼ = ∂ϑⱼ/∂qᵢ = −2κ qᵢ q̇ⱼ / μ² and M = I/μ.
function hhvm_ω(Ω, t, q, v, params)
    @unpack κ = params
    μ = inverse_mass(q, κ)
    Ω .= 0
    Ω[1, 2] = -2κ * (q[1] * v[2] - q[2] * v[1]) / μ^2
    Ω[2, 1] = -Ω[1, 2]
    for i in 1:2
        Ω[i, 2 + i] = -1 / μ
        Ω[2 + i, i] = 1 / μ
    end
    nothing
end

"""
    odeproblem(x₀ = x₀; timespan, timestep, parameters)

`ODEProblem` for the state `x = (q, p)`, with the Hamiltonian as invariant `h`.
"""
function odeproblem(x₀ = x₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP,
        parameters = default_parameters())
    ODEProblem(hhvm_ode_v, timespan, timestep, x₀; invariants = (h = hamiltonian,),
        parameters = parameters)
end

"""
    hodeproblem(q₀ = q₀, p₀ = p₀; timespan, timestep, parameters)

`HODEProblem` of Hamilton's equations.
"""
function hodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    HODEProblem(
        hhvm_v, hhvm_f, hamiltonian, timespan, timestep, q₀, p₀; parameters = parameters)
end

"""
    lodeproblem(q₀ = q₀, p₀ = p₀; timespan, timestep, parameters)

`LODEProblem` of the regular Lagrangian, with `p₀` the canonical momentum.
"""
function lodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    LODEProblem(hhvm_ϑ, hhvm_lf, hhvm_g, hhvm_ω, lagrangian, timespan, timestep, q₀, p₀;
        v̄ = hhvm_v, invariants = (h = hamiltonian,), parameters = parameters)
end

end
