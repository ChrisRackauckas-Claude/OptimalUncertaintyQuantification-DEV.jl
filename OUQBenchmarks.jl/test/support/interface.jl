const OUQBENCHMARK_EXPECTED_STATUSES = Set([:ok, :missing, :unsupported])
const OUQBENCHMARK_BACKEND_IDS = Set([:optimization_oracle, :optimization_symbolic, :jump])

"""
    OUQBenchmarkMethodSpec

Declarative description of one method/backend/objective combination that the
integrative test harness should attempt for a benchmark problem. The spec does
not build an `OUQSystem` or `OUQProblem`; it records what the harness should
construct and whether the current codebase is expected to support it.
"""
struct OUQBenchmarkMethodSpec
    objective::Symbol
    algorithm::Symbol
    backend::Symbol
    expected::Symbol
    parammap::Symbol
    kwargs::NamedTuple
    reason::String
    tags::Set{Symbol}

    function OUQBenchmarkMethodSpec(
        objective::Symbol,
        algorithm::Symbol,
        backend::Symbol,
        expected::Symbol;
        parammap::Symbol = :default,
        kwargs::NamedTuple = (;),
        reason::AbstractString = "",
        tags = Set{Symbol}(),
    )
        expected in OUQBENCHMARK_EXPECTED_STATUSES ||
            throw(ArgumentError("Unknown expected method status: $expected"))
        backend in OUQBENCHMARK_BACKEND_IDS ||
            throw(ArgumentError("Unknown backend id: $backend"))
        return new(
            objective,
            algorithm,
            backend,
            expected,
            parammap,
            kwargs,
            String(reason),
            Set{Symbol}(tags),
        )
    end
end

"""
    OUQBenchmarkProblemSpec

Standard test-local representation of an OUQ benchmark problem. Benchmark
authors provide random variables, constraints, objectives, algorithm selectors,
and method expectations here; the test harness owns all construction and solve
steps so migrated examples remain uniform.
"""
struct OUQBenchmarkProblemSpec
    id::Symbol
    family::Symbol
    random_variable_map::Any
    constraints::Vector
    objectives::Dict{Symbol,Any}
    parameters::Any
    parammaps::Dict{Symbol,Any}
    algorithms::Dict{Symbol,Any}
    methods::Vector{OUQBenchmarkMethodSpec}
    expectations::Dict{Symbol,Any}
    tags::Set{Symbol}
    notes::Vector{String}
end

"""
    benchmark_method_matrix(; objectives, algorithms, backends, expected, reasons)

Create a rectangular list of `OUQBenchmarkMethodSpec`s from problem-level
objective, algorithm, and backend ids. `expected` overrides default `:missing`
statuses per `(objective, algorithm, backend)` tuple, letting each problem state
its compatibility matrix without hand-writing repetitive method entries.
"""
function benchmark_method_matrix(;
    objectives,
    algorithms,
    backends = [:optimization_oracle, :optimization_symbolic, :jump],
    expected = Dict{Tuple{Symbol,Symbol,Symbol},Symbol}(),
    reasons = Dict{Tuple{Symbol,Symbol,Symbol},String}(),
    default_expected::Symbol = :missing,
)
    methods = OUQBenchmarkMethodSpec[]
    for objective in objectives, algorithm in algorithms, backend in backends
        key = (objective, algorithm, backend)
        status = get(expected, key, default_expected)
        reason = get(reasons, key, "")
        push!(
            methods,
            OUQBenchmarkMethodSpec(
                objective,
                algorithm,
                backend,
                status;
                reason,
            ),
        )
    end
    return methods
end

"""
    mark_expected!(expected, status, objectives, algorithms, backends)

Populate a method expectation dictionary for all combinations in the provided
objective, algorithm, and backend id collections. This is a compact way to
declare supported and intentionally unsupported regions of a benchmark matrix.
"""
function mark_expected!(expected, status::Symbol, objectives, algorithms, backends)
    for objective in objectives, algorithm in algorithms, backend in backends
        expected[(objective, algorithm, backend)] = status
    end
    return expected
end
