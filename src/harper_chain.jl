@doc raw"""
# Harper Chain

Periodic chain of ``d`` oscillators, each with the Hamiltonian ``-\cos q - \cos p - \cos(q + p)``,
coupled through their positions,
```math
H(q, p) = - \sum_{j=1}^{d} \bigl(\cos q_j + \cos p_j + \cos(q_j + p_j)\bigr)
          - \varepsilon \sum_{j=1}^{d} \cos(q_j - q_{j+1}) , \qquad q_{d+1} = q_1 .
```
The single oscillator is the Hamiltonian of the Harper model [harper1955single](@cite),
``-\cos q - \cos p``, with the third term of a triangular lattice added, which makes it
nonseparable. Hamilton's equations read
```math
\begin{aligned}
\dot{q}_j &= \sin p_j + \sin(q_j + p_j) , \\
\dot{p}_j &= - \sin q_j - \sin(q_j + p_j)
             - \varepsilon \bigl(\sin(q_j - q_{j+1}) - \sin(q_{j-1} - q_j)\bigr) .
\end{aligned}
```
Since ``\partial^2 H / \partial p_j^2 = \cos p_j + \cos(q_j + p_j)`` changes sign, ``H`` is not
convex in ``p``, the map ``p \mapsto \dot{q}`` is not globally invertible, and the system has no
global regular Lagrangian ``L(q, \dot{q})``. Every term of ``H`` is a function of a single linear
combination ``w^\top z`` of ``z = (q, p)``, and the terms fall into three groups whose members
Poisson-commute: those in ``q`` only, those in ``p`` only, and those in ``q_j + p_j``. The flow of
each group is an explicit shear, which `sodeproblem` provides for splitting methods.

For ``d = 1`` the coupling is constant. For ``d = 2`` the periodic sum counts the single bond
twice, so the two oscillators are coupled with strength ``2 \varepsilon``. The default initial
condition for ``d = 1`` is ``(q_0, p_0) = (2, 0)``; `initial_condition(d)` gives
``q_j = 1 + \sin(j)/2``, ``p_j = 3 \cos(j) / 10`` for ``d > 1``.

System parameters:
* `ε`: coupling strength (default `0.5`)
"""
module HarperChain

using GeometricEquations: HODEProblem, ODEProblem, SODEProblem
using Parameters: @unpack

export hamiltonian, initial_condition
export odeproblem, hodeproblem, sodeproblem
export default_parameters

const DEFAULT_TIMESPAN = (0.0, 100.0)
const DEFAULT_TIMESTEP = 0.05

"""
    default_parameters(::Type{T} = Float64)

Default parameters `(ε = T(0.5),)`.
"""
default_parameters(::Type{T} = Float64) where {T} = (ε = T(0.5),)

"""
    initial_condition(d::Int = 1)

Default initial condition `(q₀, p₀)` of a chain of `d` oscillators.
"""
function initial_condition(d::Int = 1)
    d >= 1 || throw(ArgumentError("the chain needs d >= 1 oscillators, got $d"))
    d == 1 && return [2.0], [0.0]
    return [1 + sin(j) / 2 for j in 1:d], [3 * cos(j) / 10 for j in 1:d]
end

const q₀, p₀ = initial_condition(1)
const x₀ = vcat(q₀, p₀)

next(j, d) = mod1(j + 1, d)
prev(j, d) = mod1(j - 1, d)

function hamiltonian(t, q, p, params)
    @unpack ε = params
    d = length(q)
    h = zero(promote_type(eltype(q), eltype(p), typeof(ε)))
    for j in 1:d
        h -= cos(q[j]) + cos(p[j]) + cos(q[j] + p[j]) + ε * cos(q[j] - q[next(j, d)])
    end
    return h
end

function hamiltonian(t, x, params)
    d = length(x) ÷ 2
    hamiltonian(t, view(x, 1:d), view(x, (d + 1):(2d)), params)
end

# ∂/∂qⱼ of the terms in q only
function ∂V(q, j, params)
    @unpack ε = params
    d = length(q)
    sin(q[j]) + ε * (sin(q[j] - q[next(j, d)]) - sin(q[prev(j, d)] - q[j]))
end

function harper_v(v, t, q, p, params)
    for j in eachindex(v)
        v[j] = sin(p[j]) + sin(q[j] + p[j])
    end
    nothing
end

function harper_f(f, t, q, p, params)
    for j in eachindex(f)
        f[j] = -∂V(q, j, params) - sin(q[j] + p[j])
    end
    nothing
end

function harper_ode_v(v, t, x, params)
    d = length(x) ÷ 2
    q, p = view(x, 1:d), view(x, (d + 1):(2d))
    harper_v(view(v, 1:d), t, q, p, params)
    harper_f(view(v, (d + 1):(2d)), t, q, p, params)
    nothing
end

# Vector fields and exact flows of the three groups of commuting terms. A group's terms leave each
# other's arguments wᵀz fixed, so its flow is z ↦ z + t Σₖ φₖ'(wₖᵀz) 𝕁wₖ.

function harper_v_q(v, t, x, params)          # terms in q only: p moves
    d = length(x) ÷ 2
    q = view(x, 1:d)
    for j in 1:d
        v[j] = 0
        v[d + j] = -∂V(q, j, params)
    end
    nothing
end

function harper_v_p(v, t, x, params)          # terms in p only: q moves
    d = length(x) ÷ 2
    for j in 1:d
        v[j] = sin(x[d + j])
        v[d + j] = 0
    end
    nothing
end

function harper_v_qp(v, t, x, params)         # terms in q + p: both move, q + p is fixed
    d = length(x) ÷ 2
    for j in 1:d
        s = sin(x[j] + x[d + j])
        v[j] = s
        v[d + j] = -s
    end
    nothing
end

for (flow, field) in ((:harper_q_q, :harper_v_q), (:harper_q_p, :harper_v_p),
    (:harper_q_qp, :harper_v_qp))
    @eval function $flow(x₁, t₁, x₀, t₀, params)
        $field(x₁, t₀, x₀, params)
        x₁ .= x₀ .+ (t₁ - t₀) .* x₁
        nothing
    end
end

"""
    odeproblem(x₀ = x₀; timespan, timestep, parameters)

`ODEProblem` for the state `x = (q, p)`, with the Hamiltonian as invariant `h`.
"""
function odeproblem(x₀ = x₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP,
        parameters = default_parameters())
    ODEProblem(harper_ode_v, timespan, timestep, x₀; invariants = (h = hamiltonian,),
        parameters = parameters)
end

"""
    hodeproblem(q₀ = q₀, p₀ = p₀; timespan, timestep, parameters)

`HODEProblem` of Hamilton's equations.
"""
function hodeproblem(q₀ = q₀, p₀ = p₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    HODEProblem(harper_v, harper_f, hamiltonian, timespan, timestep, q₀, p₀;
        parameters = parameters)
end

"""
    sodeproblem(x₀ = x₀; timespan, timestep, parameters)

`SODEProblem` of the splitting of ``H`` into its terms in ``q`` only, in ``p`` only and in
``q_j + p_j``, each with its exact flow, for the state `x = (q, p)`.
"""
function sodeproblem(x₀ = x₀; timespan = DEFAULT_TIMESPAN, timestep = DEFAULT_TIMESTEP,
        parameters = default_parameters())
    SODEProblem((harper_v_q, harper_v_p, harper_v_qp),
        (harper_q_q, harper_q_p, harper_q_qp), timespan, timestep, x₀;
        v̄ = harper_ode_v, invariants = (h = hamiltonian,), parameters = parameters)
end

end
