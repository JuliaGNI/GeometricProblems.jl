using Documenter
using GeometricProblems
using DocumenterCitations

const bib = CitationBibliography(joinpath(@__DIR__, "src", "GeometricProblems.bib"))

makedocs(;
    plugins = [bib],
    sitename = "GeometricProblems.jl",
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", nothing) == "true",
        assets = [
            asset("https://juliagni.github.io/GeometricFigures.jl/figures.css"; islocal = false),
        ]
    ),
    pages = ["Home" => "index.md",
        "Diagnostics" => "diagnostics.md",
        "ABC Flow" => "abc_flow.md",
        "Chaplygin Sleigh" => "chaplygin_sleigh.md",
        "Coupled Harmonic Oscillator" => "coupled_harmonic_oscillator.md",
        "Cylinder Wake" => "cylinder_wake.md",
        "Damped Cubic Oscillator" => "damped_cubic_oscillator.md",
        "Damped Linear Oscillator" => "damped_linear_oscillator.md",
        "Damped Nonlinear Oscillator" => "damped_nonlinear_oscillator.md",
        "Double Pendulum" => "double_pendulum.md",
        "Fermi–Pasta–Ulam Problem" => "fermi_pasta_ulam.md",
        "Guiding-Centre Dynamics in 4d" => "guiding_center_4d.md",
        "Harmonic Oscillator" => "harmonic_oscillator.md",
        "Harper Chain" => "harper_chain.md",
        "Heavy Top" => "heavy_top.md",
        "Hénon–Heiles System" => "henon_heiles.md",
        "Hénon–Heiles System with Variable Mass" => "henon_heiles_variable_mass.md",
        "Hopf Normal Form" => "hopf_normal_form.md",
        "Hyperbolic System" => "hyperbolic_system.md",
        "Inner Solar System" => "inner_solar_system.md",
        "Kepler Problem" => "kepler_problem.md",
        "Kubo Oscillator" => "kubo_oscillator.md",
        "Linear Wave Equation" => "linear_wave.md",
        "Lorenz Attractor" => "lorenz_attractor.md",
        "Lotka-Volterra 2d" => "lotka_volterra_2d.md",
        "Lotka-Volterra 3d" => "lotka_volterra_3d.md",
        "Lotka-Volterra 4d" => "lotka_volterra_4d.md",
        "Massless Charged Particle" => "massless_charged_particle.md",
        "Mathematical Pendulum" => "pendulum.md",
        "Nonlinear Oscillators" => "nonlinear_oscillators.md",
        "Nonseparable Oscillator" => "nonseparable_oscillator.md",
        "Outer Solar System" => "outer_solar_system.md",
        "Perturbed Pendulum" => "perturbed_pendulum.md",
        "Perturbed Pendulum (time-dependent)" => "perturbed_pendulum_time_dependent.md",
        "Point Vortices" => "point_vortices.md",
        "Point Vortices (linear)" => "point_vortices_linear.md",
        "Rigid Body" => "rigid_body.md",
        "Spring Pendulum" => "spring_pendulum.md",
        "Three Body Problem" => "three_body_problem.md",
        "Toda Lattice" => "toda_lattice.md",
        "Uncoupled Nonlinear Oscillator" => "uncoupled_nonlinear_oscillator.md",
        "Van der Pol Oscillator" => "van_der_pol_oscillator.md",
        "Initial conditions" => ["bump" => "initial_condition.md",]
    ]
)

deploydocs(
    repo = "github.com/JuliaGNI/GeometricProblems.jl",
    devurl = "latest",
    devbranch = "main"
)
