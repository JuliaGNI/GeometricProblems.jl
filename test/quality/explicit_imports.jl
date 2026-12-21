using ExplicitImports
using GeometricProblems
using Test

# Each name in an ignore tuple carries its owner in a comment.
const NON_PUBLIC_IMPORTS = (
    :log, # NaNMath
)
const NON_PUBLIC_QUALIFIED = (
    :parameter_types, # GeometricEquations
)
const DIAGNOSTICS_PLOTS_NON_PUBLIC_IMPORTS = (
    :subscript, # GeometricProblems.Diagnostics
)
const POINCARE_NON_PUBLIC_QUALIFIED = (
    :DEFAULT_FIRST_PLAN,  # PoincareInvariants
    :DEFAULT_SECOND_PLAN  # PoincareInvariants
)

# `ExplicitImports` walks any extension already loaded in the session, so the root check
# includes the extension ignore lists; each extension `@testset` enforces its own subset.
test_explicit_imports(
    GeometricProblems;
    no_implicit_imports = false, # problem submodules use implicit imports
    all_explicit_imports_are_public = (;
        ignore = (NON_PUBLIC_IMPORTS..., DIAGNOSTICS_PLOTS_NON_PUBLIC_IMPORTS...)
    ),
    all_qualified_accesses_are_public = (;
        ignore = (NON_PUBLIC_QUALIFIED..., POINCARE_NON_PUBLIC_QUALIFIED...)
    )
)

using CairoMakie

@testset "DiagnosticsPlots" begin
    ext = Base.get_extension(GeometricProblems, :DiagnosticsPlots)
    @test ext isa Module
    test_explicit_imports(
        ext;
        no_implicit_imports = false, # uses implicit `using Makie`
        all_explicit_imports_are_public = (; ignore = DIAGNOSTICS_PLOTS_NON_PUBLIC_IMPORTS)
    )
end

for name in (
    :GuidingCenter4dPlots,
    :HarmonicOscillatorPlots,
    :LorenzAttractorPlots,
    :LotkaVolterra2dPlots,
    :LotkaVolterra3dPlots,
    :LotkaVolterra4dPlots,
    :MasslessChargedParticlePlots,
    :PendulumPlots,
    :PointVorticesPlots
)
    @testset "$name" begin
        ext = Base.get_extension(GeometricProblems, name)
        @test ext isa Module
        test_explicit_imports(
            ext;
            no_implicit_imports = false # uses implicit `using Makie`
        )
    end
end

using PoincareInvariants

for name in (
    :GuidingCenter4dPoincareInvariants,
    :LotkaVolterra2dPoincareInvariants,
    :MasslessChargedParticlePoincareInvariants
)
    @testset "$name" begin
        ext = Base.get_extension(GeometricProblems, name)
        @test ext isa Module
        test_explicit_imports(
            ext;
            no_implicit_imports = false, # uses implicit `using PoincareInvariants`
            all_qualified_accesses_are_public = (; ignore = POINCARE_NON_PUBLIC_QUALIFIED)
        )
    end
end
