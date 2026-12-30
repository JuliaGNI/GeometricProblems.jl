# Nonseparable Oscillator

```@docs
GeometricProblems.NonseparableOscillator
```

## Example

Integrating the default `hodeproblem()` from Tao's initial value on the level set ``H = 5`` with
the Gauss method with two stages traces the closed orbit and keeps the energy error bounded:

```@example nonseparable_oscillator
using GeometricProblems.NonseparableOscillator
using GeometricEquations: parameters
using GeometricIntegrators: Gauss, integrate
using CairoMakie

prob = hodeproblem(; timespan = (0.0, 100.0), timestep = 0.05)
sol = integrate(prob, Gauss(2))
H = [hamiltonian(0.0, sol.q[n], sol.p[n], parameters(prob)) for n in eachindex(sol.q)]

fig = Figure(size = (900, 360))
ax1 = Axis(fig[1, 1]; xlabel = "q", ylabel = "p", aspect = DataAspect())
lines!(ax1, [q[1] for q in sol.q], [p[1] for p in sol.p])
ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "H(t) - H(0)")
lines!(ax2, collect(sol.t), collect(H .- H[begin]))
fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.NonseparableOscillator]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

tao2016explicit
```
