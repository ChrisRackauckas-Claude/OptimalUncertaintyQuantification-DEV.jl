module OUQBenchmarks

import SciMLBase
import CommonSolve: solve
import JuMP
import OUQBase: OUQProblem, OUQSystem

export OUQBenchmarkBuilder, OUQBenchmarkSuite, add_benchmark!, run_ouq_benchmark

"""
    OUQBenchmarkBuilder(; id, random_variable_map, constraints, objectives,
        reduction_algs, backends, parameters = nothing, parammap = nothing,
        problem_kwargs = (;), solver = nothing, solver_kwargs = (;), tests = Dict(),
        overrides = nothing)

Store one benchmark problem as ordinary data. `run_ouq_benchmark` takes the
Cartesian product of `objectives`, `reduction_algs`, and `backends`, solves each
problem, and returns objective values for the objectives listed in `tests`.

`overrides` selects per-combination behaviour: a callable
`(objective_name, reduction_alg, backend) -> Union{Nothing, NamedTuple}`. A
`nothing` return keeps the builder-level defaults; a NamedTuple may carry any of
- `solver` / `solver_kwargs` — replace the builder defaults for this combination
  (e.g. Ipopt for constrained Winkler problems while Stenger keeps BBO),
- `problem_kwargs` — merged over the builder `problem_kwargs`
  (e.g. `(; adtype = AutoForwardDiff())` for the constrained Oracle formulation),
- `skip = true` with an optional `skip_reason` — mark the combination as not
  meaningfully solvable (reported with status `:skipped`, not as a failure).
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
    overrides::Any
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
        overrides = nothing,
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
        overrides,
    )
end

"""
    OUQBenchmarkSuite()

Mutable collection of benchmark definitions loaded by the test runner. Problem
files add one `OUQBenchmarkBuilder` to the suite when they are included.
"""
mutable struct OUQBenchmarkSuite
    benchmarks::Dict{Symbol, OUQBenchmarkBuilder}
end

OUQBenchmarkSuite() = OUQBenchmarkSuite(Dict{Symbol, OUQBenchmarkBuilder}())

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

# Backend-specific solve: Optimization.jl problems go through `solve`; JuMP
# models are solved JuMP-style (optimizer attached, then optimize!). JuMP solver
# options travel inside `optimizer_with_attributes`, not solver_kwargs.
function _solve_model(model::SciMLBase.OptimizationProblem, solver; kwargs...)
    solution = solve(model, solver; kwargs...)
    return (; value = solution.objective, solution = solution)
end

function _solve_model(model::JuMP.AbstractModel, optimizer; kwargs...)
    isempty(kwargs) || throw(
        ArgumentError(
            "JuMP solver options must be passed via optimizer_with_attributes; got solver_kwargs $(keys(kwargs))",
        ),
    )
    JuMP.set_optimizer(model, optimizer)
    JuMP.set_silent(model)
    JuMP.optimize!(model)
    return (; value = JuMP.objective_value(model), solution = model)
end

"""
    run_ouq_benchmark(benchmark)

Build and solve every Cartesian-product combination for objectives that have an
expected value in `benchmark.tests`. Combinations marked `skip` by
`benchmark.overrides` are reported with status `:skipped` (with the reason in the
`error` field) instead of being built.
"""
function run_ouq_benchmark(benchmark::OUQBenchmarkBuilder)
    isempty(benchmark.tests) && return NamedTuple[]

    results = NamedTuple[]
    for (objective_name, expected) in pairs(benchmark.tests)
        for reduction_alg in benchmark.reduction_algs, backend in benchmark.backends
            combo =
                benchmark.overrides === nothing ? nothing :
                benchmark.overrides(objective_name, reduction_alg, backend)
            combo = combo === nothing ? (;) : combo
            if get(combo, :skip, false)
                push!(
                    results,
                    (;
                        status = :skipped,
                        benchmark = benchmark.id,
                        objective = objective_name,
                        reduction_alg = reduction_alg,
                        backend = backend,
                        expected = expected,
                        value = nothing,
                        solution = nothing,
                        error = get(combo, :skip_reason, "skipped by benchmark overrides"),
                    ),
                )
                continue
            end
            try
                objective = benchmark.objectives[objective_name]
                solver = get(combo, :solver, benchmark.solver)
                solver_kwargs = get(combo, :solver_kwargs, benchmark.solver_kwargs)
                solver === nothing &&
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

                problem_kwargs =
                    merge(benchmark.problem_kwargs, get(combo, :problem_kwargs, (;)))
                if benchmark.parammap !== nothing
                    problem_kwargs = merge((; parammap = benchmark.parammap), problem_kwargs)
                end
                problem = OUQProblem(system, backend; problem_kwargs...)
                solved = _solve_model(problem.optim_model, solver; solver_kwargs...)
                push!(
                    results,
                    (;
                        status = :ok,
                        benchmark = benchmark.id,
                        objective = objective_name,
                        reduction_alg = reduction_alg,
                        backend = backend,
                        expected = expected,
                        value = solved.value,
                        solution = solved.solution,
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
