# Hénon–Heiles System with Variable Mass

```@docs
GeometricProblems.HenonHeilesVariableMass
```

## Example

The default `hodeproblem()` integrated with the Gauss method with two stages:

```@example henon_heiles_variable_mass
using GeometricProblems.HenonHeilesVariableMass
using GeometricEquations: parameters
using GeometricIntegrators: Gauss, integrate
using CairoMakie

prob = hodeproblem(; timespan = (0.0, 100.0), timestep = 0.05)
sol = integrate(prob, Gauss(2))
H = [hamiltonian(0.0, sol.q[n], sol.p[n], parameters(prob)) for n in eachindex(sol.q)]

fig = Figure(size = (900, 360))
ax1 = Axis(fig[1, 1]; xlabel = "q₁", ylabel = "q₂", aspect = DataAspect())
lines!(ax1, [q[1] for q in sol.q], [q[2] for q in sol.q])
ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "H(t) - H(0)")
lines!(ax2, collect(sol.t), collect(H .- H[begin]))
fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.HenonHeilesVariableMass]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

henon1964applicability
```
