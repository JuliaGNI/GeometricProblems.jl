# Guiding-Centre Dynamics in 4d

## Cartesian coordinates

```@docs
GeometricProblems.GuidingCenter4d
```

```@eval
using GeometricIntegrators
using GeometricProblems.GuidingCenter4d
using CairoMakie

ode = odeproblem()
sol = integrate(ode, Gauss(2))

fig = plot_phase_portrait(sol)
save("guiding_center_4d.svg", fig)

nothing
```

![Poloidal projection (R, x₃) of the trapped guiding-centre orbit in Cartesian coordinates](guiding_center_4d.svg)

```@autodocs
Modules = [GeometricProblems.GuidingCenter4d]
Order   = [:constant, :type, :macro, :function]
```


## Boozer coordinates

```@docs
GeometricProblems.GuidingCenter4dBoozer
```

```@eval
using GeometricIntegrators
using GeometricProblems.GuidingCenter4dBoozer
using CairoMakie

ode = odeproblem()
sol = integrate(ode, Gauss(2))

fig = plot_phase_portrait(sol)
save("guiding_center_4d_boozer.svg", fig)

nothing
```

![Pseudo-Cartesian poloidal projection (√(2ψ) cos θ, √(2ψ) sin θ) of the passing guiding-centre orbit in Boozer coordinates](guiding_center_4d_boozer.svg)

```@autodocs
Modules = [GeometricProblems.GuidingCenter4dBoozer]
Order   = [:constant, :type, :macro, :function]
```
