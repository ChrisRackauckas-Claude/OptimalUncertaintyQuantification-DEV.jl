using SafeTestsets, Pkg
using Test

using OptimalUncertaintyQuantification

# SUBPACKAGE TESTS
const GROUP = get(ENV, "GROUP", "All")

@time begin
    if GROUP == "All"
        # OVERALL TESTS: 
        @info "Testing top level package"
        @safetestset "Moore Greitzer" begin
            include("ODESystems/Moore_Greitzer/OptimizationProblem.jl")
        end

        @info "Testing SpatialBranchAndBound.jl"
        include(
            joinpath(dirname(@__DIR__), "lib/SpatialBranchAndBound.jl/test/runtests.jl"),
        )

        @info "Testing DiscreteMeasures.jl"
        Pkg.test("DiscreteMeasures")

        @info "Testing IntervalEigenSolvers.jl"
        Pkg.test("IntervalEigenSolvers")

        @info "Testing CanonicalMoments.jl"
        Pkg.test("CanonicalMoments")
        # include(joinpath(dirname(@__DIR__), "lib/CanonicalMoments.jl/test/runtests.jl"))

    else # Parallelization only in v1.12
        subpkg_test_path = joinpath(dirname(@__DIR__), "lib", GROUP*".jl/test/runtests.jl")
        include(subpkg_test_path)
    end
end

#= Switch to this when Julia v1.12 comes out: 
 if GROUP == "All" || GROUP == "Core"
    dev_subpkg("SpatialBranchAndBound.jl")
    dev_subpkg("CanonicalMoments.jl")
end

@time begin
    if GROUP == "All" || GROUP == "Core"
        # TODO
    else
        dev_subpkg(GROUP*".jl")
        subpkg_path = joinpath(dirname(@__DIR__), "lib", GROUP*".jl")
        Pkg.test(PackageSpec(name = GROUP, path = subpkg_path))
    end
end
 =#
