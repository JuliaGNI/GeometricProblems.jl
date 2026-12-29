@doc raw"""
    PerturbedPendulumTimeDependent

The pendulum of `PerturbedPendulum` with a perturbation whose phase rotates in time. The
Hamiltonian is
```math
H(t, q, p) = \frac{p^2}{2} - \omega^2 \cos(q) - A(t) \, q \, p ,
```
where ``q`` is the angle, ``p`` is the conjugate momentum, and
```math
A(t) = \frac{\epsilon}{10} \left[ 3 \sin(2 \varphi) + 7 \sin(3 \varphi) \right] ,
\qquad
\varphi = \phi + \Omega t .
```
The corresponding Lagrangian is
```math
L(t, q, \dot{q}) = \frac{\dot{q}^2}{2} + \omega^2 \cos(q)
                 + A(t) \, q \, \dot{q} + \frac{1}{2} A(t)^2 q^2 .
```

The Hamiltonian depends on time, so the energy ``H`` is not conserved along a trajectory. With
``\Omega = 0`` the phase is constant, and the problem is that of `PerturbedPendulum`.

System parameters:
* `ω`: natural frequency of the unperturbed pendulum
* `ϵ`: perturbation amplitude
* `ϕ`: perturbation phase at ``t = 0``
* `Ω`: angular frequency of the perturbation phase
"""
module PerturbedPendulumTimeDependent

using EulerLagrange
using Parameters

export hamiltonian, lagrangian
export hodeproblem, lodeproblem
export hamiltonian_system, lagrangian_system
export default_parameters

const DEFAULT_TIMESTEP = 0.1
const DEFAULT_TIMESPAN = (0.0, 10.0)

const q₀ = [0.5]
const p₀ = [0.0]

function default_parameters(::Type{T} = Float64) where {T}
    (ω = T(0.5), ϵ = T(0.5), ϕ = T(π) / 3, Ω = one(T))
end

# The perturbation coefficient A(t). The factors 3/10 and 7/10 are written with integers, because
# the literals 0.3 and 0.7 promote `Float32` data to `Float64`.
function perturbation(t, params)
    @unpack ϵ, ϕ, Ω = params
    φ = ϕ + Ω * t
    ϵ * (3 * sin(2 * φ) + 7 * sin(3 * φ)) / 10
end

# velocity from momentum: q̇ = ∂H/∂p = p - A q
function θ̇(v, t, q, p, params)
    v[1] = p[1] - perturbation(t, params) * q[1]
    nothing
end

function hamiltonian(t, q, p, params)
    @unpack ω = params
    A = perturbation(t, params)
    p[1]^2 / 2 - ω^2 * cos(q[1]) - A * q[1] * p[1]
end

function lagrangian(t, q, v, params)
    @unpack ω = params
    A = perturbation(t, params)
    v[1]^2 / 2 + ω^2 * cos(q[1]) + A * q[1] * v[1] + A^2 * q[1]^2 / 2
end

function hamiltonian_system(parameters::NamedTuple)
    t, q, p = hamiltonian_variables(1)
    sparams = symbolize(parameters)
    HamiltonianSystem(hamiltonian(t, q, p, sparams), t, q, p, sparams; nanmath = true)
end

function lagrangian_system(parameters::NamedTuple)
    t, x, v = lagrangian_variables(1)
    sparams = symbolize(parameters)
    LagrangianSystem(lagrangian(t, x, v, sparams), t, x, v, sparams; nanmath = true)
end

"""
    hodeproblem(q₀, p₀; timespan, timestep, parameters)

Hamiltonian formulation of the perturbed pendulum with a phase that rotates in time.

Constructor with default arguments:
```
hodeproblem(
    q₀ = $(q₀),
    p₀ = $(p₀);
    timespan   = $(DEFAULT_TIMESPAN),
    timestep   = $(DEFAULT_TIMESTEP),
    parameters = $(default_parameters())
)
```
"""
function hodeproblem(q₀ = q₀, p₀ = p₀;
        timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP,
        parameters = default_parameters())
    HODEProblem(hamiltonian_system(parameters), timespan, timestep, q₀, p₀;
        parameters = parameters)
end

"""
    lodeproblem(q₀, p₀; timespan, timestep, parameters)

Lagrangian formulation of the perturbed pendulum with a phase that rotates in time.

Constructor with default arguments:
```
lodeproblem(
    q₀ = $(q₀),
    p₀ = $(p₀);
    timespan   = $(DEFAULT_TIMESPAN),
    timestep   = $(DEFAULT_TIMESTEP),
    parameters = $(default_parameters())
)
```
"""
function lodeproblem(q₀ = q₀, p₀ = p₀;
        timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP,
        parameters = default_parameters())
    LODEProblem(lagrangian_system(parameters), timespan, timestep, q₀, p₀;
        v̄ = θ̇, parameters = parameters)
end

end
