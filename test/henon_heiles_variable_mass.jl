using Test
using ForwardDiff
using GeometricIntegrators
using GeometricProblems.HenonHeilesVariableMass
using GeometricProblems.HenonHeilesVariableMass: q₀, p₀
using GeometricProblems: HenonHeilesPotential
using GeometricSolutions

@testset "$(rpad("Henon Heiles with variable mass",80))" begin
    params = default_parameters()

    ode_sol = integrate(odeproblem(), Gauss(2))
    hode_sol = integrate(hodeproblem(), Gauss(2))
    lode_sol = integrate(lodeproblem(), Gauss(2))

    # three independent formulations of the same flow
    maxdiff(a, b) = maximum(maximum(abs.(a[n] .- b[n])) for n in eachindex(b))
    @test maxdiff([x[1:2] for x in ode_sol.q], hode_sol.q) < 1E-12
    @test maxdiff([x[3:4] for x in ode_sol.q], hode_sol.p) < 1E-12
    @test relative_maximum_error(hode_sol.q, lode_sol.q) < 1E-10
    @test relative_maximum_error(hode_sol.p, lode_sol.p) < 1E-10

    H₀ = hamiltonian(0.0, q₀, p₀, params)
    H = [hamiltonian(0.0, hode_sol.q[n], hode_sol.p[n], params)
         for n in eachindex(hode_sol.q)]
    @test maximum(abs.(H .- H₀)) < 1E-4 * abs(H₀)

    # the two-form is [N − Nᵀ  −Mᵀ; M  0] with N and M the transposed Jacobians of ϑ in q and q̇
    q, v = [0.3, -0.2], [0.5, 0.4]
    function ϑ(q, v)
        p = similar(q, promote_type(eltype(q), eltype(v)))
        HenonHeilesVariableMass.hhvm_ϑ(p, 0.0, q, v, params)
        p
    end
    N = transpose(ForwardDiff.jacobian(x -> ϑ(x, v), q))
    M = transpose(ForwardDiff.jacobian(w -> ϑ(q, w), v))
    Ω = zeros(4, 4)
    HenonHeilesVariableMass.hhvm_ω(Ω, 0.0, q, v, params)
    @test Ω ≈ [N-transpose(N) -transpose(M); M zeros(2, 2)]

    # ϑ and f are the derivatives of L in q̇ and q, and H is the Legendre transform of L
    L(q, v) = lagrangian(0.0, q, v, params)
    p, f = ϑ(q, v), zeros(2)
    HenonHeilesVariableMass.hhvm_lf(f, 0.0, q, v, params)
    @test p ≈ ForwardDiff.gradient(w -> L(q, w), v)
    @test f ≈ ForwardDiff.gradient(x -> L(x, v), q)
    @test hamiltonian(0.0, q, p, params) ≈ sum(p .* v) - L(q, v)

    # κ = 0 is the Hénon–Heiles system
    params₀ = (λ = 1.0, κ = 0.0)
    timespan, timestep = (0.0, 10.0), 0.1
    sol₀ = integrate(hodeproblem(; timespan, timestep, parameters = params₀), Gauss(2))
    ref₀ = integrate(HenonHeilesPotential.hodeproblem(q₀, p₀; timespan, timestep), Gauss(2))
    @test relative_maximum_error(sol₀.q, ref₀.q) < 1E-12
    @test relative_maximum_error(sol₀.p, ref₀.p) < 1E-11
end
