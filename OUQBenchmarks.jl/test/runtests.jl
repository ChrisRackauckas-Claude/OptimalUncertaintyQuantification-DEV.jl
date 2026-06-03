using Test
using ModelingToolkit
using OUQBase
using Optimization
using Symbolics

"""
    parse_ouqbenchmark_group(args)

Parse `--group <name>` from the test runner command line. The default `:all`
group runs registry validation, method construction, and solver smoke tests.
Family groups such as `flood` and `engagement-zones` reuse the same matrix tests
with a filtered problem registry.
"""
function parse_ouqbenchmark_group(args)
    index = findfirst(==("--group"), args)
    if index === nothing
        return :all
    elseif index == length(args)
        throw(ArgumentError("--group requires a group name"))
    else
        return Symbol(args[index + 1])
    end
end

const OUQBENCHMARK_GROUP = parse_ouqbenchmark_group(ARGS)

include("support/interface.jl")
include("support/harness.jl")
include("problems/flood.jl")
include("problems/engagement_zones.jl")
include("problems/registry.jl")

const OUQBENCHMARK_GROUP_FILES = Dict{Symbol,Vector{String}}(
    :all => ["construction_smoke.jl", "method_matrix.jl", "solver_smoke.jl"],
    Symbol("method-matrix") => ["method_matrix.jl"],
    :flood => ["construction_smoke.jl", "method_matrix.jl"],
    Symbol("engagement-zones") => ["construction_smoke.jl", "method_matrix.jl"],
    :solver_smoke => ["solver_smoke.jl"],
    Symbol("solver-smoke") => ["solver_smoke.jl"],
)

files = get(OUQBENCHMARK_GROUP_FILES, OUQBENCHMARK_GROUP) do
    throw(ArgumentError("Unknown OUQBenchmarks test group: $(OUQBENCHMARK_GROUP)"))
end

@testset "OUQBenchmarks $(OUQBENCHMARK_GROUP)" begin
    for file in files
        include(file)
    end
end
