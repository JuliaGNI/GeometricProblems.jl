# The rigid body 

The free rigid body (Euler's equations) is a Lie–Poisson system whose motion conserves the
Casimir $\lVert x \rVert^2$. Every trajectory therefore stays on a sphere of constant radius, so
each initial condition below is chosen as a unit vector — a point on the unit sphere. The specific
parametrisations (e.g. `[sin θ, 0, cos θ]` vs. the module default `[cos θ, 0, sin θ]`) only select
different starting orientations on that sphere; any unit vector is an equally valid initial
condition. The example integrates an ensemble of such initial conditions and draws the resulting
trajectories on the sphere:

```@example 
using GeometricProblems.RigidBody: odeensemble
using GeometricIntegrators: integrate, ImplicitMidpoint
using GeometricEquations: EnsembleProblem
using GeometricSolutions: GeometricSolution
using CairoMakie

ics = [
        [sin(1.1), 0., cos(1.1)],
        [sin(2.1), 0., cos(2.1)],
        [sin(2.2), 0., cos(2.2)],
        [0., sin(1.1), cos(1.1)],
        [0., sin(1.5), cos(1.5)], 
        [0., sin(1.6), cos(1.6)]
        ]

ensemble_problem = odeensemble(ics)
ensemble_solution = integrate(ensemble_problem, ImplicitMidpoint())

function plot_geometric_solution!(p, solution::GeometricSolution; kwargs...)
    lines!(p, solution.q[:, 1].parent, solution.q[:, 2].parent, solution.q[:, 3].parent; kwargs...)
end

function sphere(r, C)   # r: radius; C: center [cx,cy,cz]
           n = 100
           u = range(-π, π; length = n)
           v = range(0, π; length = n)
           x = C[1] .+ r * cos.(u) * sin.(v)'
           y = C[2] .+ r * sin.(u) * sin.(v)'
           z = C[3] .+ r * ones(n) * cos.(v)'
           return x, y, z
       end

fig, ax, plt = surface(sphere(1., [0., 0., 0.])..., alpha = .6)

for (i, solution) in zip(1:length(ensemble_solution), ensemble_solution.s)
    plot_geometric_solution!(ax, solution; label = "trajectory "*string(i), linewidth=2)
end

fig
```

## Lie–Poisson Formulation

In angular-momentum variables ``q \in \mathbb{R}^3``, the free rigid body is a non-canonical
Lie–Poisson system ``\dot{q} = P(q) \nabla H(q)`` on ``\mathfrak{so}(3)^*`` with rotational
energy [`GeometricProblems.RigidBody.hamiltonian`](@ref)
``H(q) = \frac{1}{2}(q_1^2 / I_1 + q_2^2 / I_2 + q_3^2 / I_3)``, Casimir invariant
[`GeometricProblems.RigidBody.casimir`](@ref) ``C(q) = \frac{1}{2}(q_1^2 + q_2^2 + q_3^2)``,
and state-dependent skew-symmetric Poisson operator
[`GeometricProblems.RigidBody.poisson_action!`](@ref)
```math
P(q) = \begin{pmatrix}
    0 & -q_3 & q_2 \\
    q_3 & 0 & -q_1 \\
    -q_2 & q_1 & 0
\end{pmatrix} , \qquad P(q) g = q \times g ,
```
which annihilates ``\nabla C(q) = q`` identically. The constructor
[`GeometricProblems.RigidBody.poissonodeproblem`](@ref) packages this structure as a
`PoissonODEProblem` with invariants `h` and `c`. Because both ``H`` and ``C`` are quadratic,
`ImplicitMidpoint()` conserves both to machine precision:

```@example rigid_body_poisson
using GeometricProblems.RigidBody
using GeometricEquations: ODEProblem, invariants, parameters
using GeometricIntegrators: ImplicitMidpoint, integrate
using GeometricSolutions: compute_invariant_error
using CairoMakie

pprob = poissonodeproblem()
pars = parameters(pprob)
sol = integrate(convert(ODEProblem, pprob), ImplicitMidpoint())

_, ΔH = compute_invariant_error(sol.t, sol.q, pars, invariants(pprob)[:h])
_, ΔC = compute_invariant_error(sol.t, sol.q, pars, invariants(pprob)[:c])

fig = Figure(size = (720, 320))
ax = Axis(fig[1, 1]; xlabel = "t", ylabel = "relative error",
    title = "Rigid body energy and Casimir conservation")
lines!(ax, collect(sol.t), collect(ΔH); label = "ΔH / H₀")
lines!(ax, collect(sol.t), collect(ΔC); label = "ΔC / C₀")
axislegend(ax)
fig
```


## Library functions

```@docs 
GeometricProblems.RigidBody
```

```@autodocs
Modules = [GeometricProblems.RigidBody]
Order = [:constant, :type, :macro, :function]
```

```@bibliography
Pages = []

bajars2023locally
```