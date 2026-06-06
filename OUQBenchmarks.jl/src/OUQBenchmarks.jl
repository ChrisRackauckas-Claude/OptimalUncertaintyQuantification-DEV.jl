module OUQBenchmarks

using OUQBase

export OUQBenchmarkBuilder,
    OUQBenchmarkRun,
    OUQBenchmarkSolver,
    build_ouq_system,
    default_ouq_backends,
    ouq_cases,
    ouq_method_matrix

const OUQBENCHMARK_EXPECTED_STATUSES = Set([:ok, :missing, :unsupported])

"""
    OUQBenchmarkRun(objective, reduction_alg, backend, expected; kwargs...)

One concrete benchmark construction request. A run selects one objective, one
reduction algorithm, and one backend from an [`OUQBenchmarkBuilder`](@ref), and
records whether that combination is expected to build successfully today.
"""
struct OUQBenchmarkRun
    objective::Symbol
    reduction_alg::Symbol
    backend::Symbol
    expected::Symbol
    parammap::Symbol
    solver::Union{Nothing,Symbol}
    kwargs::NamedTuple
    reason::String
    tags::Set{Symbol}

    function OUQBenchmarkRun(
        objective::Symbol,
        reduction_alg::Symbol,
        backend::Symbol,
        expected::Symbol;
        parammap::Symbol = :default,
        solver::Union{Nothing,Symbol} = nothing,
        kwargs::NamedTuple = (;),
        reason::AbstractString = "",
        tags = Set{Symbol}(),
    )
        expected in OUQBENCHMARK_EXPECTED_STATUSES ||
            throw(ArgumentError("Unknown expected benchmark status: $expected"))
        return new(
            objective,
            reduction_alg,
            backend,
            expected,
            parammap,
            solver,
            kwargs,
            String(reason),
            Set{Symbol}(tags),
        )
    end
end

"""
    OUQBenchmarkSolver(algorithm; kwargs...)

Optional solver profile for future solve-level benchmarks. The current CI
matrix only builds `OUQSystem` and `OUQProblem`, but keeping solver metadata in
the builder avoids changing the author-facing format when solve smoke tests are
added later.
"""
struct OUQBenchmarkSolver
    algorithm::Any
    kwargs::NamedTuple
end

OUQBenchmarkSolver(algorithm; kwargs...) = OUQBenchmarkSolver(algorithm, (; kwargs...))

"""
    OUQBenchmarkBuilder(id, family; kwargs...)

Declarative benchmark description. The builder stores mathematical ingredients
and the requested construction runs; the test harness expands each run into an
`OUQSystem` and `OUQProblem` immediately before testing.
"""
struct OUQBenchmarkBuilder
    id::Symbol
    family::Symbol
    random_variable_map::Any
    constraints::Vector
    objectives::Dict{Symbol,Any}
    reduction_algs::Dict{Symbol,Any}
    backends::Dict{Symbol,Any}
    runs::Vector{OUQBenchmarkRun}
    parameters::Any
    parammaps::Dict{Symbol,Any}
    solvers::Dict{Symbol,Any}
    expectations::Dict{Symbol,Any}
    tags::Set{Symbol}
    notes::Vector{String}
end

"""
    default_ouq_backends()

Return the standard backend selectors used by migrated OUQBenchmarks examples.
Examples can override this by passing their own `backends` named tuple to
[`OUQBenchmarkBuilder`](@ref).
"""
function default_ouq_backends()
    return (;
        optimization_oracle = OptimizationLang(Oracle()),
        optimization_symbolic = OptimizationLang(Symbolic()),
        jump = JuMPLang(),
    )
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
    ouq_cases(; objectives, reduction_algs, backends)

Return `(objective, reduction_alg, backend)` tuples for a rectangular method
block. Problem files use this to mark supported or intentionally unsupported
regions without spelling every run by hand.
"""
function ouq_cases(; objectives, reduction_algs, backends)
    cases = Tuple{Symbol,Symbol,Symbol}[]
    for objective in _symbol_vector(objectives),
        reduction_alg in _symbol_vector(reduction_algs),
        backend in _symbol_vector(backends)
        push!(cases, (objective, reduction_alg, backend))
    end
    return cases
end

function _mark_cases!(expected, status::Symbol, cases)
    for case in cases
        length(case) == 3 ||
            throw(ArgumentError("Expected a 3-tuple `(objective, reduction_alg, backend)`, got $case"))
        expected[(Symbol(case[1]), Symbol(case[2]), Symbol(case[3]))] = status
    end
    return expected
end

"""
    ouq_method_matrix(; objectives, reduction_algs, backends, ok, unsupported, missing)

Create the standard run matrix for one benchmark builder. Unlisted combinations
default to `:missing`, which is the status for backend/reduction methods that
have not been ported into the active OUQBase include graph yet.
"""
function ouq_method_matrix(;
    objectives,
    reduction_algs,
    backends = keys(default_ouq_backends()),
    ok = (),
    unsupported = (),
    missing = (),
    default_expected::Symbol = :missing,
)
    expected = Dict{Tuple{Symbol,Symbol,Symbol},Symbol}()
    _mark_cases!(expected, :ok, ok)
    _mark_cases!(expected, :unsupported, unsupported)
    _mark_cases!(expected, :missing, missing)

    runs = OUQBenchmarkRun[]
    for objective in _symbol_vector(objectives),
        reduction_alg in _symbol_vector(reduction_algs),
        backend in _symbol_vector(backends)
        key = (objective, reduction_alg, backend)
        push!(runs, OUQBenchmarkRun(objective, reduction_alg, backend, get(expected, key, default_expected)))
    end
    return runs
end

function OUQBenchmarkBuilder(
    id::Symbol,
    family::Symbol;
    random_variable_map,
    constraints,
    objectives,
    reduction_algs,
    backends = default_ouq_backends(),
    runs,
    parameters = nothing,
    parammaps = (; default = nothing),
    solvers = (;),
    expectations = (;),
    tags = Symbol[],
    notes = String[],
)
    return OUQBenchmarkBuilder(
        id,
        family,
        random_variable_map,
        collect(constraints),
        _symbol_key_dict(objectives),
        _symbol_key_dict(reduction_algs),
        _symbol_key_dict(backends),
        collect(runs),
        parameters,
        _symbol_key_dict(parammaps),
        _symbol_key_dict(solvers),
        _symbol_key_dict(expectations),
        _symbol_set(tags),
        String.(collect(notes)),
    )
end

"""
    build_ouq_system(builder, run)

Expand one benchmark run into the concrete `OUQSystem` it requests. `OUQProblem`
construction is intentionally left in the test harness because it is a direct
one-line use of the selected backend and optional parameter map.
"""
function build_ouq_system(builder::OUQBenchmarkBuilder, run::OUQBenchmarkRun)
    if builder.parameters === nothing
        return OUQSystem(;
            objective = builder.objectives[run.objective],
            constraints = builder.constraints,
            random_variable_map = builder.random_variable_map,
            reduction_alg = builder.reduction_algs[run.reduction_alg],
        )
    else
        return OUQSystem(;
            objective = builder.objectives[run.objective],
            constraints = builder.constraints,
            random_variable_map = builder.random_variable_map,
            reduction_alg = builder.reduction_algs[run.reduction_alg],
            parameters = builder.parameters,
        )
    end
end

end # module OUQBenchmarks
