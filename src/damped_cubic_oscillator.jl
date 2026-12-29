@doc raw"""
# Damped Cubic Oscillator

Two-dimensional damped oscillator with purely cubic vector field:
```math
\begin{aligned}
\dot{x} &= \alpha x^3 + \omega y^3 , \\
\dot{y} &= -\omega x^3 + \alpha y^3 .
\end{aligned}
```

System parameters:
* `α`: cubic damping coefficient
* `ω`: cubic coupling frequency

For ``\alpha = 0`` the system is conservative with invariant ``V(x, y) = (x^4 + y^4)/4``, whereas
for ``\alpha < 0`` it satisfies ``\dot{V} = \alpha (x^6 + y^6) \le 0`` and spirals inward toward
the origin.
"""
module DampedCubicOscillator

using GeometricEquations

export odeproblem, default_parameters

const DEFAULT_TIMESPAN = (0.0, 25.0)
const DEFAULT_TIMESTEP = 0.01

const q₀ = [2.0, 0.0]

default_parameters(::Type{T} = Float64) where {T} = (α = T(-0.1), ω = T(2.0))

function damped_cubic_oscillator_v(v, t, x, params)
    (; α, ω) = params
    x1_3 = x[1]^3
    x2_3 = x[2]^3
    v[1] = α * x1_3 + ω * x2_3
    v[2] = -ω * x1_3 + α * x2_3
    nothing
end

"ODE problem for the damped cubic oscillator."
function odeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    ODEProblem(damped_cubic_oscillator_v, timespan, timestep, q₀; parameters = parameters)
end

end
