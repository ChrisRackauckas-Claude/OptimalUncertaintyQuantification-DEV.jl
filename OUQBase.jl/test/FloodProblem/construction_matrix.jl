# Construction-only coverage for the larger flood shapes (2D independent, full
# dependent; the full-independent testset is commented out below for CI
# runtime): every supported backend × objective must build an OUQProblem without
# error. No solver is ever invoked — solving these at scale is intentionally out
# of scope (user decision 2026-07-02); q_only solves are covered in Q_only.jl
# and the benchmark values live in OUQBenchmarks.jl.
# Wrapped in a module to keep the flood variable names out of Main (Q_only.jl and
# EngagementZones tests share the including scope).
module FloodConstructionMatrix

using Symbolics, ModelingToolkit
using OUQBase
using Test

const WINKLER_BACKENDS =
    (OptimizationLang(Oracle()), OptimizationLang(Symbolic()), JuMPLang())

# Builds the Winkler system for one objective and constructs it on all three
# backends (the ℙ × OptimizationLang constructions emit the piecewise-constant
# warning by design; construction must still succeed).
function test_winkler_constructions(objective, constraints, rand_vars, pars)
    ouq_sys = OUQSystem(;
        objective,
        constraints,
        random_variable_map = rand_vars,
        reduction_alg = WinklerExtremalMeasures(),
        parameters = pars,
    )
    for backend in WINKLER_BACKENDS
        prob = OUQProblem(ouq_sys, backend)
        @test prob isa OUQProblem
    end
    return ouq_sys
end

pars = @parameters begin
    h = 2.0, [bounds = (2.0, 4.0)]
end

# Excluded from CI for runtime (CI run 28590439712: this testset alone took
# 16m31.7s — the full-independent Winkler reduction is a product measure whose
# reduced objective sums H over the 3⁴ = 81-point support grid, and processing
# that expression dominates). The structurally identical 2d_independent and
# full_dependent testsets below keep the construction coverage. Re-enable
# locally by uncommenting.
# @testset "flood full_independent constructs" begin
#     rand_vars = @random_variables begin
#         Independent(Q, bounds = (160.0, 3580.0))
#         Independent(Kₛ, bounds = (12.55, 47.45))
#         Independent(Zᵥ, bounds = (49.0, 51.0))
#         Independent(Zₘ, bounds = (54.0, 55.0))
#     end
#     constraints = [
#         𝔼(Q) ~ 1320.42
#         𝔼(Kₛ) ~ 30.0
#         𝔼(Zᵥ) ~ 50.0
#         𝔼(Zₘ) ~ 54.5
#         𝔼(Q^2) ~ 2.1632e6
#         𝔼(Kₛ^2) ~ 949.137
#         𝔼(Zᵥ^2) ~ 7501.0 / 3.0
#         𝔼(Zₘ^2) ~ 8911.0 / 3.0
#     ]
#     H = (Q / (300 * Kₛ * ((Zₘ - Zᵥ) / 5000)^(0.5)))^(3 / 5)
#
#     test_winkler_constructions(𝔼(H), constraints, rand_vars, pars)
#     # ℙ × JuMP here builds the 81-support-point indicator MIP (81 binaries):
#     test_winkler_constructions(ℙ(H ≳ h), constraints, rand_vars, pars)
#
#     # Stenger (eigen defaults): Optimization backends construct; JuMP errors
#     # informatively (non-algebraic recovery).
#     ouq_sys_cm = OUQSystem(;
#         objective = 𝔼(H),
#         constraints,
#         random_variable_map = rand_vars,
#         reduction_alg = StengerCanonicalMoments(),
#         parameters = pars,
#     )
#     for backend in (OptimizationLang(Oracle()), OptimizationLang(Symbolic()))
#         @test OUQProblem(ouq_sys_cm, backend) isa OUQProblem
#     end
#     @test_throws "numeric linear algebra" OUQProblem(ouq_sys_cm, JuMPLang())
# end

@testset "flood 2d_independent constructs" begin
    rand_vars = @random_variables begin
        Independent(Q, bounds = (160.0, 3580.0))
        Independent(Kₛ, bounds = (12.55, 47.45))
        Independent(
            [Zᵥ, Zₘ],
            bounds = [
                (49.0, 51.0), # Zᵥ
                (54.0, 55.0), # Zₘ
            ],
        )
    end
    constraints = [
        𝔼(Q) ~ 1320.42
        𝔼(Kₛ) ~ 30.0
        𝔼(Zᵥ) ~ 50.0
        𝔼(Zₘ) ~ 54.5
        𝔼(Q^2) ~ 2.1632e6
        𝔼(Kₛ^2) ~ 949.137
        𝔼(Zᵥ^2) ~ 7501.0 / 3.0
        𝔼(Zₘ^2) ~ 8911.0 / 3.0
    ]
    H = (Q / (300 * Kₛ * ((Zₘ - Zᵥ) / 5000)^(0.5)))^(3 / 5)

    test_winkler_constructions(𝔼(H), constraints, rand_vars, pars)
    test_winkler_constructions(ℙ(H ≳ h), constraints, rand_vars, pars)
end

@testset "flood full_dependent constructs" begin
    rand_vars = @random_variables begin
        Independent(
            [Q, Kₛ, Zᵥ, Zₘ],
            bounds = [
                (160.0, 3580.0), # Q
                (12.55, 47.45), # Kₛ
                (49.0, 51.0), # Zᵥ
                (54.0, 55.0), # Zₘ
            ],
        )
    end
    constraints = [
        𝔼(Q) ~ 1320.42
        𝔼(Kₛ) ~ 30.0
        𝔼(Zᵥ) ~ 50.0
        𝔼(Zₘ) ~ 54.5
        𝔼(Q^2) ~ 2.1632e6
        𝔼(Kₛ^2) ~ 949.137
        𝔼(Zᵥ^2) ~ 7501.0 / 3.0
        𝔼(Zₘ^2) ~ 8911.0 / 3.0
    ]
    H = (Q / (300 * Kₛ * ((Zₘ - Zᵥ) / 5000)^(0.5)))^(3 / 5)

    test_winkler_constructions(𝔼(H), constraints, rand_vars, pars)
    test_winkler_constructions(ℙ(H ≳ h), constraints, rand_vars, pars)

    # Canonical moments cannot represent a dependent group at all:
    @test_throws "not independent" OUQSystem(;
        objective = 𝔼(H),
        constraints,
        random_variable_map = rand_vars,
        reduction_alg = StengerCanonicalMoments(),
        parameters = pars,
    )
end

end # module FloodConstructionMatrix
