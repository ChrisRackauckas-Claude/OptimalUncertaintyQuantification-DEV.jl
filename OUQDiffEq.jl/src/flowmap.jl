# Flowmap observables for dynamic OUQ. Every `EvalAt(τ)(state)` term in an
# objective is lowered to an opaque call term of the single generic function
# `evalat_f(τ, evaluator, StateRef(state), u0_values...)`; the evaluator argument
# carries all algorithm-specific data explicitly (design per
# _agent/plan_dynamic.md and the interface converged in
# wt_ode_in_loop/_agent/conversation_log.md: one stable generic function — time
# and state are data, not names; no global context; SciML symbolic indexing
# `sol(τ; idxs = state)`).

"""
    StateRef(state)

Opaque wrapper for the MTK state (or observed variable) an `evalat_f` term
selects. Keeping the symbolic state out of the traced expression tree makes
codegen embed it as constant data for `sol(τ; idxs = ...)` instead of treating
it as a free variable of the optimization.
"""
struct StateRef{S}
    state::S
end

"""
    PointwiseFlowmapEvaluator(problem, alg, solve_kwargs, uncertain_states)

Pointwise flowmap (`PointwiseSolveFlowmapAlgorithm`): each `evalat_f` call
remakes `problem` with only the *uncertain* initial conditions overridden
(deterministic entries stay as built by `OUQIVPModel`, incl. MTK defaults) and
solves the ODE. No reachability machinery is involved on this path.
"""
struct PointwiseFlowmapEvaluator{P,A,K,S}
    problem::P
    alg::A
    solve_kwargs::K
    "States with uncertain initial conditions, positionally matching the evalat_f value arguments."
    uncertain_states::S
end

"""
    ReachabilityFlowmapEvaluator(state_enclosures, dom, ordered_unknowns, uncertain_positions)

Reachability flowmap at ONE timeslice τ: per-state TaylorModel enclosures over
the normalized initial-condition box, obtained from a flowpipe solved once at
problem construction. `dom` is full-dimensional — random-variable bounds on
uncertain dimensions, zero radius on deterministic ones — and
`uncertain_positions` records which dimensions the evalat_f value arguments fill.
"""
struct ReachabilityFlowmapEvaluator{S,D,U}
    state_enclosures::S
    dom::D
    ordered_unknowns::U
    uncertain_positions::Vector{Int}
end

# Normalization into the TaylorModel domain [-1,1]^n. Boundary points are kept
# inside the domain by CLAMPING (ulp-scale effect for supports at the bounds),
# replacing PR #51's `+1e-4` radius pad, which distorted off-center coordinates
# by up to ~radius·1e-4. Zero-radius (deterministic) dimensions have a zero
# numerator by construction and map to 0 through the eps floor.
function normalize_to_dom(x, dom)
    normalized =
        (x .- RA.center(dom)) ./ max.(RA.radius_hyperrectangle(dom), eps(Float64))
    return clamp.(normalized, -1.0, 1.0)
end

"""
    evalat_f(τ, evaluator, state_ref, u0_values...)

Runtime value of `state(τ)` as a function of the uncertain initial conditions —
the single generic operation every `EvalAt(τ)(state)` objective term lowers to.
Dispatch on `evaluator` selects the flowmap algorithm.
"""
function evalat_f(τ, ev::PointwiseFlowmapEvaluator, state_ref::StateRef, u0_values...)
    local_prob = SciMLBase.remake(ev.problem; u0 = Dict(ev.uncertain_states .=> u0_values))
    sol = SciMLBase.solve(local_prob, ev.alg; ev.solve_kwargs...)
    return sol(τ; idxs = state_ref.state)
end

function evalat_f(τ, ev::ReachabilityFlowmapEvaluator, state_ref::StateRef, u0_values...)
    point = collect(float.(RA.center(ev.dom)))
    for (position, value) in zip(ev.uncertain_positions, u0_values)
        point[position] = value
    end
    normalized = normalize_to_dom(point, ev.dom)
    state_index = findfirst(isequal(state_ref.state), ev.ordered_unknowns)
    state_index === nothing && error(
        "State $(state_ref.state) is not an ODE unknown; the reachability flowmap " *
        "only evaluates unknowns (observed variables require PointwiseSolveFlowmapAlgorithm).",
    )
    # Returns the raw enclosure INTERVAL: interval arithmetic propagates through
    # whatever condition/integrand expression the value feeds, and the
    # sense-conservative collapse happens at the indicator/integrand resolvers
    # below (possibly/certainly semantics) — replacing PR #51's fixed
    # `inf`-collapse, whose appropriateness depended on the inequality direction.
    return ev.state_enclosures[state_index](normalized)
end

#########################################################################
# Sense-conservative resolution of interval-valued quantities.
#
# The reachability evalat_f yields intervals; the pointwise evalat_f yields
# exact reals — and `inf(x::Real) == x == sup(x)`, so BOTH evaluators flow
# through the same functions (possibly ≡ certainly ≡ exact for points).
#
# The sense-collapse happens ONCE, at the objective ROOT (see
# `reduce_dynamic_objective`): 𝔼/ℙ nodes stay interval-valued — ℙ through
# `indicator_enclosure` below, 𝔼 by leaving the integrand enclosure untouched —
# and ordinary interval arithmetic (Interval <: Real) carries a guaranteed
# enclosure through ANY compound expression, after which the root applies
# `interval_upper_value` (MaxSense) / `interval_lower_value` (MinSense).
# Previously the collapse was applied PER NODE with a resolver picked from the
# global sense (possibly/certainly for ℙ, sup/inf for 𝔼), which reverses the
# conservatism for negative-polarity terms — maximizing 𝔼(a) − 𝔼(b) took
# sup(a) − sup(b) where an upper bound needs sup(a) − inf(b), and 1 − ℙ(A)
# resolved A with the wrong endpoint (pr_review.md P1, fixed 2026-07-04).
#
# For the event written in ≤-normal-form (Δ ≤ 0):
#   - possibly:  the enclosure ADMITS the event   (inf(Δ) ≤ 0) — over-approx.;
#   - certainly: the enclosure IMPLIES the event  (sup(Δ) ≤ 0) — under-approx.
# Comparisons are done through inf/sup explicitly because IntervalArithmetic
# errors on ambiguous `isless(::Interval, ...)`.
possibly_indicator(Δ) = inf(Δ) <= 0.0
certainly_indicator(Δ) = sup(Δ) <= 0.0
interval_upper_value(v) = sup(v)
interval_lower_value(v) = inf(v)

# Tightest interval enclosure of the event indicator 𝟙(Δ ≤ 0):
# [certainly, possibly] — thin 1 when the enclosure clears the threshold, thin 0
# when it misses it, [0, 1] when Δ straddles 0. Pointwise (exact Float) Δ takes
# the fast path so the pointwise pipeline never manufactures intervals (interval
# arithmetic's outward rounding would otherwise perturb exact values by ulps).
# `interval` is IntervalArithmetic's constructor (in scope like inf/sup above).
indicator_enclosure(Δ) =
    interval(float(certainly_indicator(Δ)), float(possibly_indicator(Δ)))
indicator_enclosure(Δ::AbstractFloat) = float(Δ <= 0.0)

# Opaque scalar call term (constant metadata mirrors evalat_term):
function opaque_scalar_term(f, arg)
    return Symbolics.term(
        f,
        Symbolics.unwrap(arg);
        vartype = Symbolics.VartypeT,
        type = Real,
        shape = UnitRange{Int64}[],
    )
end

# Substitution and codegen rebuild terms via maketerm, which re-infers the
# symtype through promote_symtype; without these, a rebuilt opaque term is not
# `<: Number` and `Num()` asserts (this is the piece `@register_symbolic` would
# provide, declared manually because evalat_f is variadic).
SymbolicUtils.promote_symtype(::typeof(evalat_f), args...) = Real
SymbolicUtils.promote_symtype(::typeof(possibly_indicator), args...) = Real
SymbolicUtils.promote_symtype(::typeof(certainly_indicator), args...) = Real
SymbolicUtils.promote_symtype(::typeof(interval_upper_value), args...) = Real
SymbolicUtils.promote_symtype(::typeof(interval_lower_value), args...) = Real
SymbolicUtils.promote_symtype(::typeof(indicator_enclosure), args...) = Real

#########################################################################
# EvalAt term discovery and lowering:

_unknown_operations(ordered_unknowns) = Dict(
    SymbolicUtils.operation(Symbolics.unwrap(u)) => u for u in ordered_unknowns
)

"""
    extract_evalat_terms(expr, ordered_unknowns)

Collect the distinct `(state, τ)` pairs from every `EvalAt`-produced
`state(τ::Number)` term in `expr`, walking through `𝔼`/`ℙ` operators,
const-wrapped conditions, and both sides of `Equation`/`Inequality`. Errors on a
state evaluated at symbolic time — dynamic objectives must pin observation
times numerically.
"""
function extract_evalat_terms(expr, ordered_unknowns)
    unknown_ops = _unknown_operations(ordered_unknowns)
    found = Tuple{Any,Float64}[]
    _walk_evalat!(found, expr, unknown_ops)
    return unique!(found)
end

function _walk_evalat!(found, node, unknown_ops)
    node = node isa Num ? Symbolics.unwrap(node) : node
    if node isa Inequality || node isa Equation
        _walk_evalat!(found, node.lhs, unknown_ops)
        _walk_evalat!(found, node.rhs, unknown_ops)
        return
    end
    Symbolics.symbolic_type(node) === Symbolics.NotSymbolic() && return
    if SymbolicUtils.isconst(node)
        return _walk_evalat!(found, SymbolicUtils.unwrap_const(node), unknown_ops)
    end
    SymbolicUtils.iscall(node) || return
    op = SymbolicUtils.operation(node)
    args = SymbolicUtils.arguments(node)
    if haskey(unknown_ops, op) && length(args) == 1
        τ = SymbolicUtils.isconst(args[1]) ? SymbolicUtils.unwrap_const(args[1]) : args[1]
        τ isa Number || error(
            "State $(node) is evaluated at a symbolic time; dynamic objectives must " *
            "use EvalAt(τ)(state) with a numeric τ.",
        )
        push!(found, (unknown_ops[op], Float64(τ)))
        return
    end
    foreach(arg -> _walk_evalat!(found, arg, unknown_ops), args)
    return
end

function evalat_term(τ, evaluator, state, uncertain_rvs)
    return Symbolics.term(
        evalat_f,
        τ,
        evaluator,
        StateRef(state),
        Symbolics.unwrap.(uncertain_rvs)...;
        vartype = Symbolics.VartypeT,
        type = Real,
        shape = SymbolicUtils.shape(Symbolics.unwrap(first(uncertain_rvs))),
    )
end

"""
    lower_evalat(expr, evaluator_for, uncertain_rvs, ordered_unknowns)

Rewrite every `state(τ::Number)` term in `expr` into the opaque
`evalat_f(τ, evaluator_for(τ), StateRef(state), uncertain_rvs...)` call term.
The uncertain initial-condition random variables become the term's symbolic
arguments — so the standard OUQBase expectation reduction substitutes measure
supports into them — while τ, the evaluator, and the state are embedded as
constant data.
"""
function lower_evalat(expr, evaluator_for, uncertain_rvs, ordered_unknowns)
    unknown_ops = _unknown_operations(ordered_unknowns)
    return _lower_evalat(expr, evaluator_for, uncertain_rvs, unknown_ops)
end

function _lower_evalat(expr, evaluator_for, uncertain_rvs, unknown_ops)
    if expr isa Inequality
        return Inequality(
            _lower_evalat(expr.lhs, evaluator_for, uncertain_rvs, unknown_ops),
            _lower_evalat(expr.rhs, evaluator_for, uncertain_rvs, unknown_ops),
            expr.relational_op,
        )
    end
    if expr isa Equation
        return Equation(
            _lower_evalat(expr.lhs, evaluator_for, uncertain_rvs, unknown_ops),
            _lower_evalat(expr.rhs, evaluator_for, uncertain_rvs, unknown_ops),
        )
    end
    node = expr isa Num ? Symbolics.unwrap(expr) : expr
    Symbolics.symbolic_type(node) === Symbolics.NotSymbolic() && return expr
    if SymbolicUtils.isconst(node)
        # ℙ stores its condition const-wrapped inside the operator term.
        return _lower_evalat(
            SymbolicUtils.unwrap_const(node), evaluator_for, uncertain_rvs, unknown_ops,
        )
    end
    rewrite_node = subnode -> begin
        SymbolicUtils.iscall(subnode) || return subnode
        op = SymbolicUtils.operation(subnode)
        haskey(unknown_ops, op) || return subnode
        args = SymbolicUtils.arguments(subnode)
        length(args) == 1 || return subnode
        τ = SymbolicUtils.isconst(args[1]) ? SymbolicUtils.unwrap_const(args[1]) : args[1]
        τ isa Number || return subnode # symbolic time is rejected by extract_evalat_terms
        return Symbolics.unwrap(
            evalat_term(Float64(τ), evaluator_for(Float64(τ)), unknown_ops[op], uncertain_rvs),
        )
    end
    rewriter = SymbolicUtils.Postwalk(rewrite_node; filter = ouq_substitute_filter)
    return rewriter(node)
end

#########################################################################
# Evaluator construction per flowmap algorithm:

function build_flowmap_evaluators(
    model::OUQIVPModel,
    flowmap_alg::PointwiseSolveFlowmapAlgorithm,
    timeslices,
    ordered_unknowns,
    uncertain_states,
    uncertain_positions,
)
    evaluator = PointwiseFlowmapEvaluator(
        model.problem,
        flowmap_alg.alg,
        flowmap_alg.kwargs,
        uncertain_states,
    )
    return τ -> evaluator, nothing
end

function build_flowmap_evaluators(
    model::OUQIVPModel,
    flowmap_alg::ReachabilityFlowmapAlgorithm,
    timeslices,
    ordered_unknowns,
    uncertain_states,
    uncertain_positions,
)
    problem = model.problem
    prob_f_iip!(dx, x, p, t) = (problem.f.f.f_iip(dx, x, p, t); dx)

    # Full-dimensional initial set: random-variable bounds on uncertain states,
    # zero-radius intervals for deterministic entries (from u0map or, for states
    # absent from u0map, the MTK default already baked into problem.u0).
    low = Float64[]
    high = Float64[]
    for (i, u) in enumerate(ordered_unknowns)
        if haskey(model.u0map, u) && model.u0map[u] isa Num
            lb, ub = ModelingToolkit.getbounds(model.u0map[u])
            push!(low, lb)
            push!(high, ub)
        else
            deterministic = haskey(model.u0map, u) ? float(model.u0map[u]) : float(problem.u0[i])
            push!(low, deterministic)
            push!(high, deterministic)
        end
    end
    dom = Hyperrectangle(low = low, high = high)
    # BlackBoxContinuousSystem directly instead of the @system macro, because the
    # macro requires a literal dim and this one is computed at runtime.
    sys = MathematicalSystems.BlackBoxContinuousSystem(prob_f_iip!, length(problem.u0))
    reach_sol = RA.solve(
        IVP(sys, dom);
        T = problem.tspan[2],
        alg = flowmap_alg.alg,
        params = problem.p,
    )
    evaluators = Dict(
        τ => ReachabilityFlowmapEvaluator(
            RA.evaluate(reach_sol(τ), τ),
            dom,
            ordered_unknowns,
            uncertain_positions,
        ) for τ in timeslices
    )
    return τ -> evaluators[τ], reach_sol
end
