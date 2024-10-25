using SafeTestsets, Pkg
using Test

using OptimalUncertaintyQuantification

# OVERALL TESTS: 
@safetestset "Moore Greitzer" begin include("ODESystems/Moore_Greitzer/OptimizationProblem.jl") end

#= # SUBPACKAGE TESTS
const GROUP = get(ENV, "GROUP", "All")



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