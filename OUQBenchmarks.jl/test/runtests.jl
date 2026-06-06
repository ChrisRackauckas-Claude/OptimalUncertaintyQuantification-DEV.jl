using Test
using ModelingToolkit
using OUQBase
using OUQBenchmarks
using Optimization
using Symbolics

"""
    parse_ouqbenchmark_group(args)

Parse `--group <name>` from the test runner command line. The default `:all`
group validates and constructs every migrated benchmark builder. Family groups
such as `flood` and `engagement-zones` reuse the same matrix tests with a
filtered builder list.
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

include("support/harness.jl")

const OUQBENCHMARK_BUILDERS = vcat(
    include("problems/flood.jl"),
    [include("problems/engagement_zones.jl")],
)

const OUQBENCHMARK_GROUP_FILES = Dict{Symbol,Vector{String}}(
    :all => ["construction_smoke.jl", "method_matrix.jl"],
    Symbol("method-matrix") => ["method_matrix.jl"],
    :flood => ["construction_smoke.jl", "method_matrix.jl"],
    Symbol("engagement-zones") => ["construction_smoke.jl", "method_matrix.jl"],
)

files = get(OUQBENCHMARK_GROUP_FILES, OUQBENCHMARK_GROUP) do
    throw(ArgumentError("Unknown OUQBenchmarks test group: $(OUQBENCHMARK_GROUP)"))
end

@testset "OUQBenchmarks $(OUQBENCHMARK_GROUP)" begin
    for file in files
        include(file)
    end
end
