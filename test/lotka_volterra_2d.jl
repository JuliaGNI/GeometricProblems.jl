using Test
using GeometricIntegrators
using GeometricIntegrators.SPARK
using GeometricProblems.LotkaVolterra2d
using GeometricSolutions
using LinearAlgebra: norm

@testset "$(rpad("Lotka-Volterra 2d",80))" begin
    ode = odeproblem()
    hodeproblem()
    iode = iodeproblem()
    podeproblem()
    lodeproblem()
    daeproblem()
    hdaeproblem()
    idae = idaeproblem()
    pdaeproblem()
    ldaeproblem()

    ref = integrate(ode, Gauss(8))

    sol = integrate(ode, Gauss(2))
    @test relative_maximum_error(sol.q, ref.q) < 5E-4

    sol = integrate(iode, MidpointProjection(VPRKGauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 5E-4

    sol = integrate(iode, SymmetricProjection(VPRKGauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 5E-4

    sol = integrate(idae, TableauVSPARKGLRKpMidpoint(2))
    @test relative_maximum_error(sol.q, ref.q) < 5E-4

    sol = integrate(idae, TableauVSPARKGLRKpSymmetric(2))
    @test relative_maximum_error(sol.q, ref.q) < 5E-4
end

@testset "$(rpad("Lotka-Volterra 2d DAE: default λ₀ matches the constraint",80))" begin
    dae = daeproblem()

    # The number of constraints is the number of entries that ϕ writes into a buffer as long as
    # the state, so the expected length is read from the constraint, not from the problem.
    ϕ = fill(NaN, length(dae.ics.q))
    LotkaVolterra2d.lotka_volterra_2d_ϕ_dae(ϕ, 0.0, dae.ics.q, parameters(dae))
    @test length(dae.ics.λ) == count(!isnan, ϕ) == 2
    @test eltype(daeproblem(Float32[2, 1, 0, 0]).ics.λ) == Float32

    # A projection solves for λ together with the state, so a λ longer than ϕ makes its
    # Jacobian singular. Newton drives ϕ to round-off in the state, whose entries are below 10.
    sol = integrate(daeproblem(timespan = (0.0, 1.0), timestep = 0.1),
        SymmetricProjection(Gauss(1)))
    @test all(λ -> length(λ) == 2, sol.λ)
    ϕₙ = zeros(2)
    for n in eachindex(sol.q)
        LotkaVolterra2d.lotka_volterra_2d_ϕ_dae(ϕₙ, sol.t[n], sol.q[n], parameters(dae))
        @test norm(ϕₙ, Inf) ≤ 100 * eps()
    end

    # Against the ODE solution, the projection with R∞ = -1 stays at q₀ with an error of 0.69;
    # with R∞ = 1 the error is 5.7e-3.
    ref = integrate(odeproblem(timespan = (0.0, 1.0), timestep = 0.1), Gauss(8))
    err = maximum(n -> norm(sol.q[n][1:2] - ref.q[n]) / norm(ref.q[n]), eachindex(ref.q))
    @test_broken err < 2e-2  # JuliaGNI/GeometricIntegrators.jl#293
end
