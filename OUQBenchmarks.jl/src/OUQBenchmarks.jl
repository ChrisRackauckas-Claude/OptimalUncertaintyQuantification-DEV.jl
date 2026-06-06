module OUQBenchmarks

export OUQBenchmarkBuilder

"""
    OUQBenchmarkBuilder(; id, random_variable_map, constraints, objectives,
        reduction_algs, backends, cases, parameters = nothing, parammaps = (; default = nothing),
        expectations = (;), tags = (), notes = ())

Store one benchmark problem exactly as the example file declares it. The builder
does not create `OUQSystem`s or `OUQProblem`s at load time; tests consume the
stored fields and build each listed case directly.
"""
struct OUQBenchmarkBuilder
    id::Symbol
    random_variable_map::Any
    constraints::Any
    objectives::Any
    reduction_algs::Any
    backends::Any
    cases::Any
    parameters::Any
    parammaps::Any
    expectations::Any
    tags::Any
    notes::Any
end

function OUQBenchmarkBuilder(;
    id::Symbol,
    random_variable_map,
    constraints,
    objectives,
    reduction_algs,
    backends,
    cases,
    parameters = nothing,
    parammaps = (; default = nothing),
    expectations = (;),
    tags = (),
    notes = (),
)
    return OUQBenchmarkBuilder(
        id,
        random_variable_map,
        constraints,
        objectives,
        reduction_algs,
        backends,
        cases,
        parameters,
        parammaps,
        expectations,
        tags,
        notes,
    )
end

end # module OUQBenchmarks
