@doc raw"""
# Cylinder Wake

Three-dimensional mean-field model of fluid flow past a circular cylinder:
```math
\begin{aligned}
\dot{x} &= \mu x - \omega y + A x z , \\
\dot{y} &= \omega x + \mu y + A y z , \\
\dot{z} &= -\lambda (z - x^2 - y^2) .
\end{aligned}
```

System parameters:
* `μ`: growth rate parameter
* `ω`: oscillation frequency
* `A`: nonlinear saturation coefficient
* `λ`: relaxation rate toward the ``\dot{z} = 0`` nullcline ``z = x^2 + y^2``

For ``\mu > 0``, ``A < 0``, and ``\lambda > 0``, trajectories spiral away from the unstable
origin near the approximate parabolic slow manifold ``z \approx x^2 + y^2`` (valid in the
fast-relaxation regime ``\lambda \gg \mu``) and converge onto the limit cycle of radius
``r^* = \sqrt{-\mu / A}`` in the plane ``z^* = -\mu / A``.
"""
module CylinderWake

using GeometricEquations

export odeproblem, default_parameters

const DEFAULT_TIMESPAN = (0.0, 100.0)
const DEFAULT_TIMESTEP = 0.02

const q₀ = [0.01, 0.0, 0.0]

function default_parameters(::Type{T} = Float64) where {T}
    (μ = T(0.1), ω = T(1.0), A = T(-0.1), λ = T(1.0))
end

function cylinder_wake_v(v, t, x, params)
    (; μ, ω, A, λ) = params
    v[1] = μ * x[1] - ω * x[2] + A * x[1] * x[3]
    v[2] = ω * x[1] + μ * x[2] + A * x[2] * x[3]
    v[3] = -λ * (x[3] - x[1]^2 - x[2]^2)
    nothing
end

"ODE problem for the mean-field cylinder wake model."
function odeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    ODEProblem(cylinder_wake_v, timespan, timestep, q₀; parameters = parameters)
end

end
