# Three Body Problem

The **planar gravitational three-body problem** models three point masses ``m_1, m_2, m_3`` moving
in a plane under their mutual Newtonian gravitational attraction. Unlike the integrable two-body
Kepler problem, the general three-body problem is non-integrable and exhibits chaotic scattering,
close encounters, and remarkable periodic choreographies—most famously the **figure-eight orbit**
discovered by Moore and proved to exist by Chenciner and Montgomery [chenciner2000remarkable](@cite),
in which three equal masses chase one another along a single closed figure-eight curve.

## Equations of Motion

Let ``q_i = (x_i, y_i)^\top \in \mathbb{R}^2`` and ``p_i = m_i \dot{q}_i \in \mathbb{R}^2``
(``i = 1, 2, 3``) denote the positions and canonical momenta of the three bodies, stacked as
``q = (q_1, q_2, q_3)^\top \in \mathbb{R}^6`` and ``p = (p_1, p_2, p_3)^\top \in \mathbb{R}^6``.
The canonical Hamiltonian is
```math
H(q, p) = \sum_{i=1}^{3} \frac{\|p_i\|^2}{2 m_i}
        - G \sum_{1 \le i < j \le 3} \frac{m_i m_j}{\|q_i - q_j\|} ,
```
with regular Lagrangian
```math
L(q, \dot{q}) = \frac{1}{2} \sum_{i=1}^{3} m_i \|\dot{q}_i\|^2
              + G \sum_{1 \le i < j \le 3} \frac{m_i m_j}{\|q_i - q_j\|} ,
```
where ``G`` is the gravitational constant (defaults ``m_1 = m_2 = m_3 = G = 1``).

Hamilton's canonical equations of motion read
```math
\dot{q}_i = \frac{p_i}{m_i} , \qquad
\dot{p}_i = -G \sum_{\substack{j = 1 \\ j \neq i}}^{3} m_i m_j \frac{q_i - q_j}{\|q_i - q_j\|^3}
\qquad (i = 1, 2, 3) .
```
The system conserves the total energy ``H``, the total linear momentum ``\sum_i p_i``, and the
total planar angular momentum ``\sum_i (x_i p_{i,y} - y_i p_{i,x})``.

The default initial condition is the figure-eight choreography of [chenciner2000remarkable](@cite)
(with period ``T \approx 6.3259`` and zero total angular momentum), in which all three bodies
remain well separated throughout the orbit. The 4096-member initial-condition grid of
[jin2020sympnets](@cite) is also available as `initial_conditions`, though every one of its
members approaches a close encounter / collision and is usable only on a window that stops short
of it—see [`GeometricProblems.ThreeBody.sympnets_initial_condition`](@ref).

## Example

Integrating the default figure-eight initial condition over one period with `ImplicitMidpoint()`
traces the closed choreography along which all three masses follow the same path:

```@example three_body_problem
using GeometricProblems.ThreeBody: hodeproblem
using GeometricIntegrators: ImplicitMidpoint, integrate
using CairoMakie
using LaTeXStrings

mred = RGBf(214 / 256, 39 / 256, 40 / 256)
mblue = RGBf(31 / 256, 119 / 256, 180 / 256)
mgreen = RGBf(44 / 256, 160 / 256, 44 / 256)

pr = hodeproblem()
sol = integrate(pr, ImplicitMidpoint())
first_body = zeros(2, length(sol.q))
second_body = zeros(2, length(sol.q))
third_body = zeros(2, length(sol.q))

for index in axes(sol.q, 1)
    data = sol.q[index]
    first_body[:, index + 1] = data[1:2]
    second_body[:, index + 1] = data[3:4]
    third_body[:, index + 1] = data[5:6]
end

fig = Figure(size = (720, 440))
ax = Axis(fig[1, 1]; xlabel = "x", ylabel = "y", aspect = DataAspect(),
    title = "Figure-eight three-body choreography")
lines!(ax, first_body[1, :], first_body[2, :]; color = mred, label = "body 1")
lines!(ax, second_body[1, :], second_body[2, :]; color = mblue, linestyle = :dash, label = "body 2")
lines!(ax, third_body[1, :], third_body[2, :]; color = mgreen, linestyle = :dot, label = "body 3")

scatter!(ax, [first_body[1, 1], second_body[1, 1], third_body[1, 1]],
    [first_body[2, 1], second_body[2, 1], third_body[2, 1]];
    color = :black, markersize = 8, label = L"t = 0")
axislegend(ax; position = :rb)

fig
```

## Library Functions

```@docs
GeometricProblems.ThreeBody
```

```@autodocs
Modules = [GeometricProblems.ThreeBody]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

chenciner2000remarkable
jin2020sympnets
```
