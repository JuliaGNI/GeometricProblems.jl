@doc raw"""
# Damped Linear Oscillator

Two-dimensional damped linear spiral oscillator:
```math
\begin{aligned}
\dot{x}_1 &= \alpha x_1 + \omega x_2 , \\
\dot{x}_2 &= -\omega x_1 + \alpha x_2 .
\end{aligned}
```

System parameters:
* `α`: linear damping rate (negative for inward spirals)
* `ω`: angular frequency

The flow is dissipative for ``\alpha \neq 0`` and has the closed-form solution
```math
\begin{aligned}
x_1(t) &= e^{\alpha (t - t_0)} \bigl(x_{1,0} \cos(\omega (t - t_0)) + x_{2,0} \sin(\omega (t - t_0))\bigr) , \\
x_2(t) &= e^{\alpha (t - t_0)} \bigl(-x_{1,0} \sin(\omega (t - t_0)) + x_{2,0} \cos(\omega (t - t_0))\bigr) .
\end{aligned}
```
"""
module DampedLinearOscillator

using GeometricEquations

export odeproblem, default_parameters, exact_solution

const DEFAULT_TIMESPAN = (0.0, 25.0)
const DEFAULT_TIMESTEP = 0.01

const q₀ = [2.0, 0.0]

default_parameters(::Type{T} = Float64) where {T} = (α = T(-0.1), ω = T(2.0))

function damped_linear_oscillator_v(v, t, x, params)
    (; α, ω) = params
    v[1] = α * x[1] + ω * x[2]
    v[2] = -ω * x[1] + α * x[2]
    nothing
end

"Closed-form solution of the damped linear oscillator at time `t` from initial state `q₀` at `t₀`."
function exact_solution(t, q₀, params = default_parameters(); t₀ = zero(t))
    (; α, ω) = params
    τ = t - t₀
    e = exp(α * τ)
    s, c = sincos(ω * τ)
    [e * (q₀[1] * c + q₀[2] * s), e * (-q₀[1] * s + q₀[2] * c)]
end

"ODE problem for the damped linear oscillator."
function odeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    ODEProblem(damped_linear_oscillator_v, timespan, timestep, q₀; parameters = parameters)
end

end
