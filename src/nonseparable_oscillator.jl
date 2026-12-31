@doc raw"""
# Nonseparable Oscillator

One-degree-of-freedom Hamiltonian system with the nonseparable Hamiltonian of
[tao2016explicit](@cite) (Section 2.1),
```math
H(q, p) = \frac{1}{2} \bigl(q^2 + 1\bigr) \bigl(p^2 + 1\bigr) .
```
Hamilton's equations read
```math
\dot{q} = \bigl(q^2 + 1\bigr) p , \qquad \dot{p} = - \bigl(p^2 + 1\bigr) q .
```
Since ``\dot{q}`` is linear in ``p``, the system has the regular Lagrangian
```math
L(q, \dot{q}) = \frac{\dot{q}^2}{2 (q^2 + 1)} - \frac{q^2 + 1}{2} ,
```
with ``p = \dot{q} / (q^2 + 1)``. All orbits are periodic. Neither ``H`` nor ``L`` splits into a
part that depends on ``q`` only and a part that depends on ``p`` only, so the explicit symplectic
splitting methods for separable Hamiltonians do not apply, which makes the system a test problem
for implicit and for extended-phase-space integrators.

The default initial condition ``(q_0, p_0) = (-3, 0)`` is that of [tao2016explicit](@cite) and
lies on the level set ``H = 5``.
"""
module NonseparableOscillator

using GeometricEquations: HODEProblem, LODEProblem, ODEProblem

export hamiltonian, lagrangian
export odeproblem, hodeproblem, lodeproblem
export default_parameters

const DEFAULT_TIMESPAN = (0.0, 100.0)
const DEFAULT_TIMESTEP = 0.1

const q₀ = [-3.0]
const p₀ = [0.0]
const x₀ = vcat(q₀, p₀)

"""
    default_parameters(::Type{T} = Float64)

The system has no parameters: returns `NamedTuple()`.
"""
default_parameters(::Type{T} = Float64) where {T} = NamedTuple()

hamiltonian(t, q, p, params) = (q[1]^2 + 1) * (p[1]^2 + 1) / 2
hamiltonian(t, x, params) = hamiltonian(t, view(x, 1:1), view(x, 2:2), params)

lagrangian(t, q, v, params) = v[1]^2 / (2 * (q[1]^2 + 1)) - (q[1]^2 + 1) / 2

function nso_v(v, t, q, p, params)
    v[1] = (q[1]^2 + 1) * p[1]
    nothing
end

function nso_f(f, t, q, p, params)
    f[1] = -(p[1]^2 + 1) * q[1]
    nothing
end

function nso_ode_v(v, t, x, params)
    v[1] = (x[1]^2 + 1) * x[2]
    v[2] = -(x[2]^2 + 1) * x[1]
    nothing
end

nso_ϑ(p, t, q, v, params) = (p[1] = v[1] / (q[1]^2 + 1); nothing)
nso_lf(f, t, q, v, params) = (f[1] = -q[1] * v[1]^2 / (q[1]^2 + 1)^2 - q[1]; nothing)
nso_g(g, t, q, v, λ, params) = (g[1] = λ[1] / (q[1]^2 + 1); nothing)

function nso_ω(Ω, t, q, params)
    m = 1 / (q[1]^2 + 1)
    Ω[1, 1] = 0
    Ω[1, 2] = -m
    Ω[2, 1] = m
    Ω[2, 2] = 0
    nothing
end

# LODE/LDAE evaluate the two-form with an extra velocity slot; ω depends only on q.
nso_ω(Ω, t, q, v, params) = nso_ω(Ω, t, q, params)

"""
    odeproblem(x₀ = x₀; timespan, timestep, parameters)

`ODEProblem` for the state `x = (q, p)`, with the Hamiltonian as invariant `h`.
"""
function odeproblem(x₀ = x₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP,
        parameters = default_parameters())
    ODEProblem(nso_ode_v, timespan, timestep, x₀; invariants = (h = hamiltonian,),
        parameters = parameters)
end

"""
    hodeproblem(q₀ = q₀, p₀ = p₀; timespan, timestep, parameters)

`HODEProblem` of Hamilton's equations.
"""
function hodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    HODEProblem(
        nso_v, nso_f, hamiltonian, timespan, timestep, q₀, p₀; parameters = parameters)
end

"""
    lodeproblem(q₀ = q₀, p₀ = p₀; timespan, timestep, parameters)

`LODEProblem` of the regular Lagrangian, with `p₀` the canonical momentum.
"""
function lodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    LODEProblem(nso_ϑ, nso_lf, nso_g, nso_ω, lagrangian, timespan, timestep, q₀, p₀;
        v̄ = nso_v, invariants = (h = hamiltonian,), parameters = parameters)
end

end
