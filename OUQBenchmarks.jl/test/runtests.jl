using Test
using ModelingToolkit
using OUQBase
using OUQBenchmarks
using Optimization
using Symbolics

"""
    parse_ouqbenchmark_group(args)

Parse `--group <name>` from the test runner command line. The default `:all`
group validates and constructs every migrated benchmark builder. Optional groups
reuse the same tests with the builders included from that problem directory.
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

const OUQBENCHMARK_FLOOD_BUILDERS = include("problems/flood.jl")
const OUQBENCHMARK_ENGAGEMENT_ZONE_BUILDERS = [include("problems/engagement_zones.jl")]
const OUQBENCHMARK_ALL_BUILDERS = vcat(
    OUQBENCHMARK_FLOOD_BUILDERS,
    OUQBENCHMARK_ENGAGEMENT_ZONE_BUILDERS,
)

const OUQBENCHMARK_BUILDER_GROUPS = Dict{Symbol,Vector{OUQBenchmarkBuilder}}(
    :all => OUQBENCHMARK_ALL_BUILDERS,
    Symbol("method-matrix") => OUQBENCHMARK_ALL_BUILDERS,
    :flood => OUQBENCHMARK_FLOOD_BUILDERS,
    Symbol("engagement-zones") => OUQBENCHMARK_ENGAGEMENT_ZONE_BUILDERS,
)

const OUQBENCHMARK_BUILDERS = get(OUQBENCHMARK_BUILDER_GROUPS, OUQBENCHMARK_GROUP) do
    throw(ArgumentError("Unknown OUQBenchmarks test group: $(OUQBENCHMARK_GROUP)"))
end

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
