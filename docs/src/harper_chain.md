# Harper Chain

```@docs
GeometricProblems.HarperChain
```

## Example

A chain of 16 oscillators, integrated with the Strang splitting of `sodeproblem`, whose three
pieces have exact explicit flows, and with the Gauss method with two stages:

```@example harper_chain
using GeometricProblems.HarperChain
using GeometricIntegrators: Gauss, Strang, integrate
using CairoMakie

q₀, p₀ = initial_condition(16)
x₀ = vcat(q₀, p₀)
params = default_parameters()
timespan, timestep = (0.0, 1000.0), 0.1

strang = integrate(sodeproblem(x₀; timespan, timestep), Strang())
gauss = integrate(hodeproblem(q₀, p₀; timespan, timestep), Gauss(2))

H₀ = hamiltonian(0.0, x₀, params)
fig = Figure(size = (600, 360))
ax = Axis(fig[1, 1]; xlabel = "t", ylabel = "H(t) - H(0)")
lines!(ax, collect(strang.t), collect([hamiltonian(0.0, x, params) - H₀ for x in strang.q]);
    label = "Strang")
lines!(ax, collect(gauss.t),
    collect([hamiltonian(0.0, gauss.q[n], gauss.p[n], params) - H₀ for n in eachindex(gauss.q)]);
    label = "Gauss(2)")
axislegend(ax)
fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.HarperChain]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

harper1955single
```
