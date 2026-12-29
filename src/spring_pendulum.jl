@doc raw"""
    SpringPendulum

A point mass on a massless spring that swings in a vertical plane under gravity. In the cartesian
coordinates ``q = (q_1, q_2)`` relative to the pivot, with ``q_2`` pointing upwards, the
Hamiltonian is
```math
H(q, p) = \frac{p_1^2 + p_2^2}{2m} + \frac{K}{2} (r - l)^2 + m g q_2 ,
\qquad
r = \sqrt{q_1^2 + q_2^2} ,
```
and the corresponding Lagrangian is
```math
L(q, \dot{q}) = \frac{m}{2} (\dot{q}_1^2 + \dot{q}_2^2) - \frac{K}{2} (r - l)^2 - m g q_2 .
```

The Hamiltonian does not depend on time, so the energy ``H`` is conserved along each trajectory.

The force of the spring is singular at ``q = 0``, where its direction is not defined. There the
equations give `NaN` for both components of the force.

System parameters:
* `m`: mass
* `l`: length of the spring at rest
* `g`: gravitational acceleration
* `K`: spring constant
"""
module SpringPendulum

using EulerLagrange
using Parameters

export hamiltonian, lagrangian
export hodeproblem, lodeproblem
export hamiltonian_system, lagrangian_system
export default_parameters

const DEFAULT_TIMESTEP = 0.01
const DEFAULT_TIMESPAN = (0.0, 6.0)

const q₀ = [1.05, 0.0]
const p₀ = [0.0, 0.0]

function default_parameters(::Type{T} = Float64) where {T}
    (m = one(T), l = one(T), g = one(T), K = T(1000))
end

# `hypot` neither overflows nor underflows where the squares of the coordinates do. `K` multiplies
# the extension before the second factor does, so with `K = 0` the square of a long extension does
# not turn `hamiltonian` and `lagrangian` into `NaN`. The generated `h` and `l` do give `NaN` there,
# because the symbolic form collects the two factors into the square. The generated force can also
# give `NaN` for `K = 0` there, because Symbolics chooses the order of its factors.
function potential(q, params)
    @unpack m, l, g, K = params
    extension = hypot(q[1], q[2]) - l
    K * extension * extension / 2 + m * g * q[2]
end

# velocity from momentum: q̇ = ∂H/∂p = p / m
function θ̇(v, t, q, p, params)
    @unpack m = params
    v[1] = p[1] / m
    v[2] = p[2] / m
    nothing
end

function hamiltonian(t, q, p, params)
    @unpack m = params
    (p[1]^2 + p[2]^2) / (2 * m) + potential(q, params)
end

function lagrangian(t, q, v, params)
    @unpack m = params
    m * (v[1]^2 + v[2]^2) / 2 - potential(q, params)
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

"""
    hodeproblem(q₀, p₀; timespan, timestep, parameters)

Hamiltonian formulation of the spring pendulum.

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

Lagrangian formulation of the spring pendulum.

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
