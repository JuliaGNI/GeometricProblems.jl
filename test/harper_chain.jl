using Test
using GeometricEquations
using GeometricIntegrators
using GeometricProblems.HarperChain
using GeometricSolutions

@testset "$(rpad("Harper Chain",80))" begin
    params = default_parameters()

    @test_throws ArgumentError initial_condition(0)

    for d in (1, 4)
        q₀, p₀ = initial_condition(d)
        x₀ = vcat(q₀, p₀)
        timespan = (0.0, 10.0)

        ode_sol = integrate(odeproblem(x₀; timespan), Gauss(2))
        hode_sol = integrate(hodeproblem(q₀, p₀; timespan), Gauss(2))
        maxdiff(a, b) = maximum(maximum(abs.(a[n] .- b[n])) for n in eachindex(b))
        @test maxdiff([x[1:d] for x in ode_sol.q], hode_sol.q) < 1E-12
        @test maxdiff([x[(d + 1):(2d)] for x in ode_sol.q], hode_sol.p) < 1E-12

        # the three groups of the splitting add up to the full vector field
        prob = sodeproblem(x₀; timespan)
        v, w = zero(x₀), zero(x₀)
        for vᵢ in GeometricEquations.functions(prob).v
            vᵢ(w, 0.0, x₀, params)
            v .+= w
        end
        HarperChain.harper_ode_v(w, 0.0, x₀, params)
        @test v ≈ w

        # Strang splitting of the exact group flows converges with order 2 to the Gauss solution
        ref = hode_sol
        err(h) = maximum(abs.(vcat(ref.q[end], ref.p[end]) .-
                              integrate(sodeproblem(x₀; timespan, timestep = h), Strang()).q[end]))
        e₁, e₂ = err(0.05), err(0.025)
        @test 3.5 < e₁ / e₂ < 4.5

        H₀ = hamiltonian(0.0, q₀, p₀, params)
        H = [hamiltonian(0.0, x, params)
             for x in integrate(sodeproblem(x₀; timespan = (0.0, 1000.0), timestep = 0.1),
            Strang()).q]
        @test maximum(abs.(H .- H₀)) < 0.05
    end
end
