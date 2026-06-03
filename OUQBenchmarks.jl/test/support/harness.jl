const OUQBENCHMARK_BACKENDS = Dict{Symbol,Any}(
    :optimization_oracle => OptimizationLang(Oracle()),
    :optimization_symbolic => OptimizationLang(Symbolic()),
    :jump => JuMPLang(),
)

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
    construct_benchmark_method(spec, method)

Attempt the full `OUQSystem` then `OUQProblem` construction pipeline for one
declared method. The returned named tuple preserves the failure kind so tests
can distinguish known unsupported combinations from newly broken supported ones.
"""
function construct_benchmark_method(
    spec::OUQBenchmarkProblemSpec,
    method::OUQBenchmarkMethodSpec,
)
    try
        system = OUQSystem(;
            objective = spec.objectives[method.objective],
            constraints = spec.constraints,
            random_variable_map = spec.random_variable_map,
            reduction_alg = spec.algorithms[method.algorithm],
            parameters = spec.parameters,
        )
        backend = OUQBENCHMARK_BACKENDS[method.backend]
        parammap = get(spec.parammaps, method.parammap, nothing)
        kwargs = method.kwargs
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
    validate_problem_spec(spec)

Check that a migrated problem spec is internally consistent before expensive
construction tests run. This catches misspelled objective, algorithm, and
backend ids at the registry boundary instead of hiding them in method failures.
"""
function validate_problem_spec(spec::OUQBenchmarkProblemSpec)
    !isempty(spec.objectives) || throw(ArgumentError("$(spec.id) has no objectives"))
    !isempty(spec.algorithms) || throw(ArgumentError("$(spec.id) has no algorithms"))
    !isempty(spec.methods) || throw(ArgumentError("$(spec.id) has no method specs"))

    for method in spec.methods
        haskey(spec.objectives, method.objective) ||
            throw(ArgumentError("$(spec.id) has unknown objective $(method.objective)"))
        haskey(spec.algorithms, method.algorithm) ||
            throw(ArgumentError("$(spec.id) has unknown algorithm $(method.algorithm)"))
        method.backend in keys(OUQBENCHMARK_BACKENDS) ||
            throw(ArgumentError("$(spec.id) has unknown backend $(method.backend)"))
        method.expected in OUQBENCHMARK_EXPECTED_STATUSES ||
            throw(ArgumentError("$(spec.id) has unknown expected status $(method.expected)"))
    end
    return true
end

"""
    problem_specs_for_group(group, specs)

Filter registered problem specs for a CLI test group. `:flood` and
`:engagement_zones` select families; matrix-oriented groups keep the full
registry so the same harness can be used by several CI shards.
"""
function problem_specs_for_group(group::Symbol, specs)
    if group == :flood
        return filter(spec -> spec.family == :flood, specs)
    elseif group == :engagement_zones || group == Symbol("engagement-zones")
        return filter(spec -> spec.family == :engagement_zones, specs)
    else
        return specs
    end
end
