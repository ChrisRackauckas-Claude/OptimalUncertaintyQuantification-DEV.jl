module OUQBenchmarks

using OUQBase
using Optimization

export OUQBenchmarkBuilder, OUQBenchmarkSuite, add_benchmark!, run_ouq_benchmark

"""
    OUQBenchmarkBuilder(; id, random_variable_map, constraints, objectives,
        reduction_algs, backends, parameters = nothing, parammap = nothing,
        problem_kwargs = (;), solver = nothing, solver_kwargs = (;), tests = Dict())

Store one benchmark problem as ordinary data. `run_ouq_benchmark` takes the
Cartesian product of `objectives`, `reduction_algs`, and `backends`, solves each
problem, and returns objective values for the objectives listed in `tests`.
"""
struct OUQBenchmarkBuilder
    id::Symbol
    random_variable_map::Any
    constraints::Any
    objectives::Any
    reduction_algs::Any
    backends::Any
    parameters::Any
    parammap::Any
    problem_kwargs::NamedTuple
    solver::Any
    solver_kwargs::NamedTuple
    tests::Any
end

function OUQBenchmarkBuilder(;
    id::Symbol,
    random_variable_map,
    constraints,
    objectives,
    reduction_algs,
    backends,
    parameters = nothing,
    parammap = nothing,
    problem_kwargs::NamedTuple = (;),
    solver = nothing,
    solver_kwargs::NamedTuple = (;),
    tests = Dict(),
)
    return OUQBenchmarkBuilder(
        id,
        random_variable_map,
        constraints,
        objectives,
        reduction_algs,
        backends,
        parameters,
        parammap,
        problem_kwargs,
        solver,
        solver_kwargs,
        tests,
    )
end

"""
    OUQBenchmarkSuite()

Mutable collection of benchmark definitions loaded by the test runner. Problem
files add one `OUQBenchmarkBuilder` to the suite when they are included.
"""
mutable struct OUQBenchmarkSuite
    benchmarks::Dict{Symbol,OUQBenchmarkBuilder}
end

OUQBenchmarkSuite() = OUQBenchmarkSuite(Dict{Symbol,OUQBenchmarkBuilder}())

"""
    add_benchmark!(suite, benchmark)

Register a benchmark by its `id`. Duplicate ids are rejected so CI fails at the
declaration boundary rather than silently overwriting an example.
"""
function add_benchmark!(suite::OUQBenchmarkSuite, benchmark::OUQBenchmarkBuilder)
    haskey(suite.benchmarks, benchmark.id) &&
        throw(ArgumentError("Duplicate OUQ benchmark id: $(benchmark.id)"))
    suite.benchmarks[benchmark.id] = benchmark
    return benchmark
end

"""
    run_ouq_benchmark(benchmark)

Build and solve every Cartesian-product combination for objectives that have an
expected value in `benchmark.tests`.
"""
function run_ouq_benchmark(benchmark::OUQBenchmarkBuilder)
    isempty(benchmark.tests) && return NamedTuple[]

    results = NamedTuple[]
    for (objective_name, expected) in pairs(benchmark.tests)
        for reduction_alg in benchmark.reduction_algs, backend in benchmark.backends
            try
                objective = benchmark.objectives[objective_name]
                benchmark.solver === nothing &&
                    throw(ArgumentError("$(benchmark.id) has tests but no solver"))

                system_kwargs = (;
                    objective = objective,
                    constraints = benchmark.constraints,
                    random_variable_map = benchmark.random_variable_map,
                    reduction_alg = reduction_alg,
                )
                system = if benchmark.parameters === nothing
                    OUQSystem(; system_kwargs...)
                else
                    OUQSystem(; system_kwargs..., parameters = benchmark.parameters)
                end

                problem_kwargs = if benchmark.parammap === nothing
                    benchmark.problem_kwargs
                else
                    merge((; parammap = benchmark.parammap), benchmark.problem_kwargs)
                end
                problem = OUQProblem(system, backend; problem_kwargs...)
                solution = solve(
                    problem.optim_model,
                    benchmark.solver;
                    benchmark.solver_kwargs...,
                )
                push!(
                    results,
                    (;
                        status = :ok,
                        benchmark = benchmark.id,
                        objective = objective_name,
                        reduction_alg = reduction_alg,
                        backend = backend,
                        expected = expected,
                        value = solution.objective,
                        solution = solution,
                        error = nothing,
                    ),
                )
            catch err
                push!(
                    results,
                    (;
                        status = :failed,
                        benchmark = benchmark.id,
                        objective = objective_name,
                        reduction_alg = reduction_alg,
                        backend = backend,
                        expected = expected,
                        value = nothing,
                        solution = nothing,
                        error = sprint(showerror, err),
                    ),
                )
            end
        end
    end
    return results
end

end # module OUQBenchmarks
