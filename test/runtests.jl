using SafeTestsets, Pkg
using Test

# OVERALL TESTS: 
@safetestset "Moore Greitzer" begin include("ODESystems/Moore_Greitzer/OptimizationProblem.jl") end

# SUBPACKAGE TESTS
const GROUP = get(ENV, "GROUP", "All")

function dev_subpkg(subpkg)
    subpkg_path = joinpath(dirname(@__DIR__), "lib", subpkg)
    Pkg.develop(PackageSpec(path = subpkg_path))
end

function activate_subpkg_env(subpkg)
    subpkg_path = joinpath(dirname(@__DIR__), "lib", subpkg)
    Pkg.activate(subpkg_path)
    Pkg.develop(PackageSpec(path = subpkg_path))
    Pkg.instantiate()
end

#= if GROUP == "All" || GROUP == "Core"
    dev_subpkg("SpatialBranchAndBound")
    dev_subpkg("CanonicalMoments")
end =#

@time begin
    if GROUP == "All" || GROUP == "Core"
        # TODO
    else
        dev_subpkg(GROUP*".jl")
        subpkg_path = joinpath(dirname(@__DIR__), "lib", GROUP*".jl")
        Pkg.test(PackageSpec(name = GROUP, path = subpkg_path))
    end
end
