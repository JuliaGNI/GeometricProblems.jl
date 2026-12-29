@doc raw"""
# Van der Pol Oscillator

Two-dimensional self-excited oscillator with nonlinear damping:
```math
\begin{aligned}
\dot{x} &= y , \\
\dot{y} &= -x + \mu (1 - x^2) y .
\end{aligned}
```

System parameters:
* `μ`: nonlinear damping strength

For ``\mu = 0`` the system reduces to the simple harmonic oscillator; for ``\mu > 0`` energy is
injected near the origin (``|x| < 1``) and dissipated at larger amplitudes (``|x| > 1``),
producing a unique attracting limit cycle.
"""
module VanDerPolOscillator

using GeometricEquations

export odeproblem, default_parameters

const DEFAULT_TIMESPAN = (0.0, 20.0)
const DEFAULT_TIMESTEP = 0.01

const q₀ = [2.0, 0.0]

default_parameters(::Type{T} = Float64) where {T} = (μ = T(2.0),)

function van_der_pol_oscillator_v(v, t, x, params)
    (; μ) = params
    v[1] = x[2]
    v[2] = -x[1] + μ * (one(x[1]) - x[1]^2) * x[2]
    nothing
end

"ODE problem for the Van der Pol oscillator."
function odeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    ODEProblem(van_der_pol_oscillator_v, timespan, timestep, q₀; parameters = parameters)
end

end
