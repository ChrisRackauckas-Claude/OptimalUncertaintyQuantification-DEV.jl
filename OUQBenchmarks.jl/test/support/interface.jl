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

const OUQ_BENCHMARK_PROBLEMS = OUQBenchmarkProblemSpec[]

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

_symbol_vector(values) = Symbol.(collect(values))
_symbol_set(values) = Set{Symbol}(_symbol_vector(values))

function _symbol_key_dict(values)
    if values isa AbstractDict
        return Dict{Symbol,Any}(Symbol(k) => v for (k, v) in values)
    elseif values isa NamedTuple
        return Dict{Symbol,Any}(Symbol(k) => v for (k, v) in pairs(values))
    elseif values isa Pair
        return Dict{Symbol,Any}(Symbol(first(values)) => last(values))
    else
        return Dict{Symbol,Any}(Symbol(k) => v for (k, v) in values)
    end
end

"""
    ouq_cases(; objectives, algorithms, backends)

Return `(objective, algorithm, backend)` tuples for a rectangular method block.
Problem files use this to mark supported or intentionally unsupported regions
without spelling every single matrix entry by hand.
"""
function ouq_cases(; objectives, algorithms, backends)
    cases = Tuple{Symbol,Symbol,Symbol}[]
    for objective in _symbol_vector(objectives),
        algorithm in _symbol_vector(algorithms),
        backend in _symbol_vector(backends)
        push!(cases, (objective, algorithm, backend))
    end
    return cases
end

function _mark_cases!(expected, status::Symbol, cases)
    for case in cases
        length(case) == 3 ||
            throw(ArgumentError("Expected a 3-tuple `(objective, algorithm, backend)`, got $case"))
        expected[(Symbol(case[1]), Symbol(case[2]), Symbol(case[3]))] = status
    end
    return expected
end

"""
    ouq_method_matrix(; objectives, algorithms, backends, ok, unsupported, missing)

Create a standard method matrix for one benchmark problem. Unlisted
combinations default to `:missing`, which is the correct status for backend
methods that have not been ported into the active OUQBase include graph yet.
"""
function ouq_method_matrix(;
    objectives,
    algorithms,
    backends = [:optimization_oracle, :optimization_symbolic, :jump],
    ok = (),
    unsupported = (),
    missing = (),
    default_expected::Symbol = :missing,
)
    expected = Dict{Tuple{Symbol,Symbol,Symbol},Symbol}()
    _mark_cases!(expected, :ok, ok)
    _mark_cases!(expected, :unsupported, unsupported)
    _mark_cases!(expected, :missing, missing)
    return benchmark_method_matrix(;
        objectives = _symbol_vector(objectives),
        algorithms = _symbol_vector(algorithms),
        backends = _symbol_vector(backends),
        expected,
        default_expected,
    )
end

"""
    ouq_benchmark_problem(id; family, random_variable_map, constraints, objectives,
                          parameters, algorithms, methods, kwargs...)

Register one problem in the standard test-local format. The caller writes a
normal OUQ example first, then passes the already-defined variables,
constraints, objectives, and relevant algorithms here. The harness, not the
problem file, constructs `OUQSystem`, `OUQProblem`, and solver calls.
"""
function ouq_benchmark_problem(
    id::Symbol;
    family::Symbol,
    random_variable_map,
    constraints,
    objectives,
    parameters,
    algorithms,
    methods,
    parammaps = (; default = nothing),
    expectations = (;),
    tags = Symbol[],
    notes = String[],
)
    return OUQBenchmarkProblemSpec(
        id,
        family,
        random_variable_map,
        collect(constraints),
        _symbol_key_dict(objectives),
        parameters,
        _symbol_key_dict(parammaps),
        _symbol_key_dict(algorithms),
        collect(methods),
        _symbol_key_dict(expectations),
        _symbol_set(tags),
        String.(collect(notes)),
    )
end

"""
    register_ouq_benchmark!(id, family; kwargs...)

Register one benchmark problem from the standard names used in example files:
`rand_vars`, `constraints`, `objectives`, `pars`, `algorithms`, and `methods`.
Problem files should stay readable as ordinary OUQ examples and use
`@register_ouq_benchmark` as their final bookkeeping line.
"""
function register_ouq_benchmark!(id::Symbol, family::Symbol; kwargs...)
    spec = ouq_benchmark_problem(id; family, kwargs...)
    push!(OUQ_BENCHMARK_PROBLEMS, spec)
    return spec
end

macro register_ouq_benchmark(id, family)
    id isa QuoteNode && (id = id.value)
    family isa QuoteNode && (family = family.value)
    id isa Symbol || throw(ArgumentError("benchmark id must be a Symbol"))
    family isa Symbol || throw(ArgumentError("benchmark family must be a Symbol"))

    return esc(quote
        register_ouq_benchmark!(
            $(QuoteNode(id)),
            $(QuoteNode(family));
            random_variable_map = rand_vars,
            constraints = constraints,
            objectives = objectives,
            parameters = pars,
            algorithms = algorithms,
            methods = methods,
            parammaps = parammaps,
            expectations = expectations,
            tags = tags,
            notes = notes,
        )
    end)
end
