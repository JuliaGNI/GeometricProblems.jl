@doc raw"""
# Hopf Normal Form

Three-dimensional augmented parametric supercritical Hopf normal form on the state
``z = (x, y, \mu)``:
```math
\begin{aligned}
\dot{x} &= \mu x - \omega y - A x (x^2 + y^2) , \\
\dot{y} &= \omega x + \mu y - A y (x^2 + y^2) , \\
\dot{\mu} &= 0 .
\end{aligned}
```

System parameters:
* `ω`: angular rotation frequency
* `A`: cubic saturation coefficient

The bifurcation parameter ``\mu`` is carried as the third state component and is exactly
conserved along trajectories. For ``A > 0``, the origin is a stable spiral for ``\mu < 0`` and
undergoes a supercritical Hopf bifurcation at ``\mu = 0`` to a stable limit cycle of radius
``r^* = \sqrt{\mu / A}`` for ``\mu > 0``.
"""
module HopfNormalForm

using GeometricEquations

export odeproblem, default_parameters, bifurcation_parameter

const DEFAULT_TIMESPAN = (0.0, 20.0)
const DEFAULT_TIMESTEP = 0.01

const q₀ = [0.5, 0.0, 0.5]

default_parameters(::Type{T} = Float64) where {T} = (ω = T(-1.0), A = T(1.0))

"Invariant returning the conserved bifurcation parameter `μ = z[3]`."
bifurcation_parameter(t, z, params) = z[3]

function hopf_normal_form_v(v, t, z, params)
    (; ω, A) = params
    x, y, μ = z[1], z[2], z[3]
    r² = x^2 + y^2
    v[1] = μ * x - ω * y - A * x * r²
    v[2] = ω * x + μ * y - A * y * r²
    v[3] = zero(μ)
    nothing
end

"ODE problem for the augmented parametric Hopf normal form."
function odeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    ODEProblem(hopf_normal_form_v, timespan, timestep, q₀;
        invariants = (μ = bifurcation_parameter,), parameters = parameters)
end

end
