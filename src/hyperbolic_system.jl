@doc raw"""
# Hyperbolic System

Two-dimensional nonlinear system with a parabolic invariant slow manifold
``y = \frac{\lambda}{\lambda - 2\mu} x^2`` (for ``\lambda \neq 2\mu``) and ``y``-nullcline
``y = x^2``:
```math
\begin{aligned}
\dot{x} &= \mu x , \\
\dot{y} &= \lambda (y - x^2) .
\end{aligned}
```

System parameters:
* `μ`: slow eigenvalue governing ``x``
* `λ`: fast eigenvalue governing relaxation toward the ``y``-nullcline ``y = x^2`` (and onto the invariant slow manifold ``y = \frac{\lambda}{\lambda - 2\mu} x^2`` for ``\lambda \neq 2\mu``)

For ``\lambda \neq 2\mu``, the closed-form solution from ``(x_0, y_0)`` at time ``t_0`` is
```math
x(t) = x_0 e^{\mu (t - t_0)} , \qquad
y(t) = \left(y_0 - \frac{\lambda}{\lambda - 2\mu} x_0^2\right) e^{\lambda (t - t_0)}
     + \frac{\lambda}{\lambda - 2\mu} x_0^2 e^{2\mu (t - t_0)} ,
```
and in the resonant case ``\lambda = 2\mu``,
```math
y(t) = \bigl(y_0 - \lambda x_0^2 (t - t_0)\bigr) e^{\lambda (t - t_0)} .
```
"""
module HyperbolicSystem

using GeometricEquations

export odeproblem, default_parameters, exact_solution

const DEFAULT_TIMESPAN = (0.0, 20.0)
const DEFAULT_TIMESTEP = 0.01

const q₀ = [1.0, 2.0]

default_parameters(::Type{T} = Float64) where {T} = (μ = T(-0.05), λ = T(-1.0))

function hyperbolic_system_v(v, t, x, params)
    (; μ, λ) = params
    v[1] = μ * x[1]
    v[2] = λ * (x[2] - x[1]^2)
    nothing
end

"Closed-form solution of the hyperbolic slow-manifold system at time `t` from initial state `q₀` at `t₀`."
function exact_solution(t, q₀, params = default_parameters(); t₀ = zero(t))
    (; μ, λ) = params
    τ = t - t₀
    x = q₀[1] * exp(μ * τ)
    Δ = 2 * μ - λ
    if iszero(Δ)
        y = (q₀[2] - λ * q₀[1]^2 * τ) * exp(λ * τ)
    elseif abs(Δ * τ) < one(Δ * τ)
        y = (q₀[2] - λ * q₀[1]^2 * (expm1(Δ * τ) / Δ)) * exp(λ * τ)
    else
        c = λ / (λ - 2 * μ)
        y = (q₀[2] - c * q₀[1]^2) * exp(λ * τ) + c * q₀[1]^2 * exp(2 * μ * τ)
    end
    [x, y]
end

"ODE problem for the two-dimensional hyperbolic slow-manifold system."
function odeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    ODEProblem(hyperbolic_system_v, timespan, timestep, q₀; parameters = parameters)
end

end
