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
    construct_benchmark_run(builder, run)

Attempt the full `OUQSystem` then `OUQProblem` construction pipeline for one
declared run. The returned named tuple preserves the failure kind so tests
can distinguish known unsupported combinations from newly broken supported ones.
"""
function construct_benchmark_run(
    builder::OUQBenchmarkBuilder,
    run::OUQBenchmarkRun,
)
    try
        system = build_ouq_system(builder, run)
        backend = builder.backends[run.backend]
        parammap = get(builder.parammaps, run.parammap, nothing)
        kwargs = run.kwargs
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
parameter-map, and solver ids at the builder boundary instead of hiding them in
method failures.
"""
function validate_benchmark_builder(builder::OUQBenchmarkBuilder)
    !isempty(builder.objectives) || throw(ArgumentError("$(builder.id) has no objectives"))
    !isempty(builder.reduction_algs) || throw(ArgumentError("$(builder.id) has no reduction algorithms"))
    !isempty(builder.backends) || throw(ArgumentError("$(builder.id) has no backends"))
    !isempty(builder.runs) || throw(ArgumentError("$(builder.id) has no runs"))

    for run in builder.runs
        haskey(builder.objectives, run.objective) ||
            throw(ArgumentError("$(builder.id) has unknown objective $(run.objective)"))
        haskey(builder.reduction_algs, run.reduction_alg) ||
            throw(ArgumentError("$(builder.id) has unknown reduction algorithm $(run.reduction_alg)"))
        haskey(builder.backends, run.backend) ||
            throw(ArgumentError("$(builder.id) has unknown backend $(run.backend)"))
        haskey(builder.parammaps, run.parammap) ||
            throw(ArgumentError("$(builder.id) has unknown parammap $(run.parammap)"))
        run.solver === nothing || haskey(builder.solvers, run.solver) ||
            throw(ArgumentError("$(builder.id) has unknown solver $(run.solver)"))
        run.expected in OUQBenchmarks.OUQBENCHMARK_EXPECTED_STATUSES ||
            throw(ArgumentError("$(builder.id) has unknown expected status $(run.expected)"))
    end
    return true
end

"""
    benchmark_builders_for_group(group, builders)

Filter benchmark builders for a CLI test group. `:flood` and
`:engagement_zones` select families; matrix-oriented groups keep the full builder
list so the same harness can be used by several CI shards.
"""
function benchmark_builders_for_group(group::Symbol, builders)
    if group == :flood
        return filter(builder -> builder.family == :flood, builders)
    elseif group == :engagement_zones || group == Symbol("engagement-zones")
        return filter(builder -> builder.family == :engagement_zones, builders)
    else
        return builders
    end
end
