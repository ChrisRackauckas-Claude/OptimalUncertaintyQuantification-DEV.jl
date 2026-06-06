const OUQBENCHMARK_EXPECTED_STATUSES = Set([:ok, :missing, :unsupported])

"""
    classify_benchmark_failure(err)

Classify construction failures for method-matrix assertions. `MethodError`
means the combination is currently missing from the loaded implementation;
canonical-moment attempts on dependent groups are intentionally unsupported.
"""
function classify_benchmark_failure(err)
    if err isa MethodError
        return :missing
    elseif err isa ErrorException && occursin("cannot use canonical moments", err.msg)
        return :unsupported
    elseif err isa ErrorException && occursin("not independent", err.msg)
        return :unsupported
    else
        return :error
    end
end

"""
    construct_benchmark_case(builder, case)

Build one benchmark case exactly as declared by an example file. The case is a
plain named tuple with `objective`, `reduction_alg`, `backend`, and `expected`
fields, plus optional `parammap` and `kwargs` fields.
"""
function construct_benchmark_case(builder::OUQBenchmarkBuilder, case)
    try
        system_kwargs = (;
            objective = builder.objectives[case.objective],
            constraints = builder.constraints,
            random_variable_map = builder.random_variable_map,
            reduction_alg = builder.reduction_algs[case.reduction_alg],
        )
        system = if builder.parameters === nothing
            OUQSystem(; system_kwargs...)
        else
            OUQSystem(; system_kwargs..., parameters = builder.parameters)
        end

        backend = builder.backends[case.backend]
        parammap = get(builder.parammaps, get(case, :parammap, :default), nothing)
        kwargs = get(case, :kwargs, (;))
        problem = if parammap === nothing
            OUQProblem(system, backend; kwargs...)
        else
            OUQProblem(system, backend; parammap, kwargs...)
        end
        return (
            status = :ok,
            failure = nothing,
            error = nothing,
            system = system,
            problem = problem,
        )
    catch err
        return (
            status = :failed,
            failure = classify_benchmark_failure(err),
            error = err,
            system = nothing,
            problem = nothing,
        )
    end
end

"""
    validate_benchmark_builder(builder)

Check that a migrated benchmark builder is internally consistent before
construction tests run. This catches misspelled objective, reduction, backend,
and parameter-map ids at the builder boundary.
"""
function validate_benchmark_builder(builder::OUQBenchmarkBuilder)
    !isempty(builder.objectives) || throw(ArgumentError("$(builder.id) has no objectives"))
    !isempty(builder.reduction_algs) || throw(ArgumentError("$(builder.id) has no reduction algorithms"))
    !isempty(builder.backends) || throw(ArgumentError("$(builder.id) has no backends"))
    !isempty(builder.cases) || throw(ArgumentError("$(builder.id) has no cases"))

    for case in builder.cases
        haskey(builder.objectives, case.objective) ||
            throw(ArgumentError("$(builder.id) has unknown objective $(case.objective)"))
        haskey(builder.reduction_algs, case.reduction_alg) ||
            throw(ArgumentError("$(builder.id) has unknown reduction algorithm $(case.reduction_alg)"))
        haskey(builder.backends, case.backend) ||
            throw(ArgumentError("$(builder.id) has unknown backend $(case.backend)"))
        haskey(builder.parammaps, get(case, :parammap, :default)) ||
            throw(ArgumentError("$(builder.id) has unknown parammap $(get(case, :parammap, :default))"))
        case.expected in OUQBENCHMARK_EXPECTED_STATUSES ||
            throw(ArgumentError("$(builder.id) has unknown expected status $(case.expected)"))
    end
    return true
end
