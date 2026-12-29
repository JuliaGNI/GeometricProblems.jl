# Toda Lattice 

The Toda lattice is a prime example of an *completely-integrable system*, i.e. a Hamiltonian system evolving in ``\mathbb{R}^{2n}`` that has ``n`` Poisson-commuting invariants of motion (see [arnold1978mathematical](@cite)). It is named after Morikazu Toda who used it to model a one-dimensional crystal [toda1967vibration](@cite).

The Hamiltonian of the Toda lattice takes the following form: 

```math
    H(q, p) = \sum_{n\in\mathbb{Z}}\left(  \frac{p_n^2}{2} + \alpha e^{q_n - q_{n+1}} \right).
```

In practice we work with a finite number of particles ``N`` and impose periodic boundary conditions: 
```math
\begin{aligned}
    q_{n+N} &  \equiv q_n \\ 
    p_{n+N} &   \equiv p_n.
\end{aligned}
```

Hence we have: 

```math 
    H(q, p) = \sum_{n=1}^{N-1} \left(  \frac{p_n^2}{2} + \alpha e^{q_n - q_{n+1}} \right) + \frac{p_N^2}{2} + \alpha e^{q_N - q_1}.
```

Passing `periodic = false` to `potential`, `∇V!`, `hamiltonian`, `lagrangian`, or any problem or
ensemble constructor selects the **open (non-periodic) Toda chain**, which omits the wrap-around
bond ``\alpha e^{q_N - q_1}``:
```math
    H_{\mathrm{open}}(q, p) = \sum_{n=1}^{N} \frac{p_n^2}{2} + \alpha \sum_{n=1}^{N-1} e^{q_n - q_{n+1}} .
```

We can model the evolution of a thin pulse in this system:

```julia
using GeometricProblems, GeometricIntegrators, CairoMakie # hide

problem = GeometricProblems.TodaLattice.hodeproblem(; timespan = (0.0, 2000.)) 
sol = integrate(problem, ImplicitMidpoint())

time_steps = 0:10:length(sol.q)

fig = Figure()
ax = Axis(fig[1, 1])
mblue = RGBf(31 / 256, 119 / 256, 180 / 256)
lines!(ax, sol.q[0, :], label = "t = $(sol.t[0])", color = mblue)
framerate = 30
mblue = 
record(fig, "toda_animation.mp4", time_steps;
    framerate = framerate) do time_step
    empty!(ax)
    lines!(ax, sol.q[time_step, :], label = "t = $(sol.t[time_step])", color = mblue)
    ylims!(ax, 0., 1.)
    axislegend(ax; position = (1.01, 1.5), labelsize = 8)
end
Docs.HTML("""<video mute autoplay loop controls src="toda_animation.mp4" />""")
```

As we can see the thin pulse separates into two smaller pulses an they start traveling in opposite directions until they meet again at time ``t\approx120``. But it is important to note that the right peak at time ``120`` is below the one at time ``0``. This is not a numerical artifact but a feature of the Toda lattice! 

A static snapshot of the initial and the evolved lattice profile can be produced directly with
CairoMakie:

```@example
using GeometricProblems.TodaLattice
using GeometricIntegrators: integrate, ImplicitMidpoint
using CairoMakie

sol_periodic = integrate(
    TodaLattice.hodeproblem(; timespan = (0.0, 100.0)), ImplicitMidpoint())
sol_open = integrate(
    TodaLattice.hodeproblem(; timespan = (0.0, 100.0), periodic = false), ImplicitMidpoint())

fig = Figure()
ax = Axis(fig[1, 1]; xlabel = "particle index n", ylabel = "qₙ",
    title = "Periodic vs. open Toda lattice profile")
lines!(ax, sol_periodic.q[0, :]; label = "initial")
lines!(ax, sol_periodic.q[end, :]; label = "final (periodic)")
lines!(ax, sol_open.q[end, :]; linestyle = :dash, label = "final (open)")
axislegend(ax)
fig
```

## Library functions

```@docs
GeometricProblems.TodaLattice
```

```@autodocs
Modules = [GeometricProblems.TodaLattice]
Order   = [:constant, :type, :macro, :function]
```

```@bibliography
Pages = []

arnold1978mathematical 
toda1967vibration
```