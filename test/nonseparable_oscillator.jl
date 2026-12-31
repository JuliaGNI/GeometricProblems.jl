using Test
using ForwardDiff
using GeometricIntegrators
using GeometricProblems.NonseparableOscillator
using GeometricProblems.NonseparableOscillator: q₀, p₀, x₀
using GeometricSolutions

@testset "$(rpad("Nonseparable Oscillator",80))" begin
    params = default_parameters()

    # Tao's initial value lies on the level set H = 5
    @test hamiltonian(0.0, q₀, p₀, params) == 5
    @test hamiltonian(0.0, x₀, params) == 5

    ode_sol = integrate(odeproblem(), Gauss(2))
    hode_sol = integrate(hodeproblem(), Gauss(2))
    lode_sol = integrate(lodeproblem(), Gauss(2))

    # three independent formulations of the same flow
    maxdiff(a, b) = maximum(maximum(abs.(a[n] .- b[n])) for n in eachindex(b))
    @test maxdiff([x[1:1] for x in ode_sol.q], hode_sol.q) < 1E-12
    @test maxdiff([x[2:2] for x in ode_sol.q], hode_sol.p) < 1E-12
    @test relative_maximum_error(hode_sol.q, lode_sol.q) < 1E-10
    @test relative_maximum_error(hode_sol.p, lode_sol.p) < 1E-10

    # the Gauss method keeps the energy error bounded and small
    H = [hamiltonian(0.0, hode_sol.q[n], hode_sol.p[n], params)
         for n in eachindex(hode_sol.q)]
    @test maximum(abs.(H .- 5)) < 1E-3

    # ϑ and f are the derivatives of L in q̇ and q, and H is the Legendre transform of L
    q, v = [0.7], [-0.4]
    L(q, v) = lagrangian(0.0, q, v, params)
    p, f = zeros(1), zeros(1)
    NonseparableOscillator.nso_ϑ(p, 0.0, q, v, params)
    NonseparableOscillator.nso_lf(f, 0.0, q, v, params)
    @test p ≈ ForwardDiff.gradient(w -> L(q, w), v)
    @test f ≈ ForwardDiff.gradient(x -> L(x, v), q)
    @test hamiltonian(0.0, q, p, params) ≈ sum(p .* v) - L(q, v)
end
