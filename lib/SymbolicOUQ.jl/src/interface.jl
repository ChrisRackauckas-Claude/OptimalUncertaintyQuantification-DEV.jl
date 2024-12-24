
struct SymbolicMeasure 
    vars
    dep
end
vars(m::SymbolicMeasure) = m.vars
dependency_structure(m::SymbolicMeasure) = m.dep

struct AdmissableSet
    measure
    cstrs
end
struct OUQSystem 
    objective
    admissible
end

"""
The `measure` function builds a SymbolicMeasure based on the given `var`s and the `dependency` structure.
`vars` is pretty simple - just a list of symbolic variables - but `dependency` is a little bit more complicated.
Variables are marked as depending on one another if they are in the same tuple in `dependency`. Suppose we have 
variables `x`, `y`, and `z`, and we know that `x`/`z` and `y` are mutually independent but that `x` and `z` depend 
on one another. We would build a measure with this information by calling `measure([x,y,z], dependency=((x,y),(z,))`.
If no `dependency` is given then we assume that all variables are dependent (e.g. `dependency=((x,y,z))` in the example).
Formally, two variables `a` and `b` depend on one another iff `(…,a,…,b,…) ∈ dependency` or `(…,b,…,a,…) ∈ dependency`.

Variables are considered to be random variables iff they appear in μ.
"""
function measure(vars; dependency=nothing) # default dependency = ((vars...,))
    # todo: sanity checks on the  tuple structure
    if isnothing(dependency)
        dependency = ((vars...,), )
    end
    return SymbolicMeasure(vars, dependency)
end

abstract type Measure end
struct JointMeasure{Ts<:Tuple{Vararg{Measure}}} <: Measure
    measures::Ts
end
struct DiracMeasure{W,C,AW<:AbstractArray{W},AC<:AbstractArray{C}} <: Measure
    support::AC
    weight::AW
end
struct CanonicalDiracMeasure{TF, TP} <: Measure
    transform::TF
    p::TP
end
weights(j::JointMeasure) = reduce(vcat, weights.(j.measures))
weights(d::DiracMeasure) = d.weight
weights(c::CanonicalDiracMeasure) = c.p
supports(j::JointMeasure) = reduce(vcat, supports.(j.measures))
supports(d::DiracMeasure) = d.support
# how to define weights/supports for canonicaldiracmeasure? not sure

function _build_submeasure(cstrs, vars::Vector, tup::Tuple, N::Int; enable_canonical_moments = true)
    for v in tup 
        @assert any(isequal(v), vars)
    end
    if enable_canonical_moments
        cm_tform, cm_cstrs = canonical_momentize(cstrs, tup)
        if !isnothing(cm_tform)
            return cm_cstrs, cm_tform
        end
    end

    dim = length(tup)
    s = gensym("s")
    if dim == 1 
        var = tup[1]
        bds = getbounds(var)
        supports = (@variables ($s)[1:N], [bounds=bds])[1]
    else
        supports = [[let si=gensym(Symbol(v)); bds=getbounds(v); (@variables ($si), [bounds=bds])[1] end for v ∈ tup] for i=1:N]
    end
    w = gensym("w")
    wis = (@variables ($w)[1:N-1], [bounds=(0.0,1.0)])[1]
    weights = [wis; 1-sum(wis)]

    return cstrs, DiracMeasure(supports, weights)
end

function winklerize_measure(cstrs, s::SymbolicMeasure, dep_N::Dict; enable_canonical_moments)
    # todo: check nonoverlapping
    dep_structure = dependency_structure(s)
    @show dep_structure
    if length(dep_structure) == 1
        return _build_submeasure(cstrs, vars(s), dep_structure[1], dep_N[dep_structure[1]]; enable_canonical_moments)
    end

    sms = []
    for dep in dep_structure
        cstrs, meas = _build_submeasure(cstrs, vars(s), dep, dep_N[dep]; enable_canonical_moments)
        push!(sms, meas)
    end

    return cstrs, JointMeasure((sms..., ))
end

weight_constraint(μ::DiracMeasure) = [sum(weights(μ)[1:end-1]) ≲ 1.0]
weight_constraint(μ::CanonicalDiracMeasure) = Symbolics.scalarize([0.0 .≲ μ.p; μ.p .≲ 1.0])
weight_constraint(μ::JointMeasure) = reduce(vcat, map(weight_constraint, μ.measures))


product_measure(μ::DiracMeasure) = μ
product_measure(μ::CanonicalDiracMeasure) = μ
function product_measure(μ::JointMeasure)
    support = []
    weight = []
    for swp in Iterators.product(map(m->[(m.support[i],w) for (i,w) ∈ enumerate(m.weight)], product_measure.(μ.measures))...)
        push!(support,((first.(swp))...,))
        push!(weight,reduce(*, last.(swp)))
    end
    return DiracMeasure(support, weight)
end
function winklerized_exp(f, μ::DiracMeasure)
    return sum(f(μ.support[i]) * μ.weight[i] for (i,s) ∈ enumerate(eachrow(μ.support)))
end

struct MemoizedTransform{TA}
    p_real::TA
    supps::TA
    wts::TA
end
mutable struct MemoizingCanonicalMeasure{TA, CDM <: CanonicalDiracMeasure}
    μ::CDM
    xform::Union{Nothing, MemoizedTransform{TA}}
    MemoizingCanonicalMeasure(μ::CDM) where CDM = new{Vector{Float64}, CDM}(μ, nothing)
end
Base.nameof(::MemoizingCanonicalMeasure) = :MemoizingCanonicalMeasure
@register_array_symbolic (f::MemoizingCanonicalMeasure)(p::AbstractArray, v::Val, i::Int) begin 
    size=(1,)
    eltype=Float64
end

function (m::MemoizingCanonicalMeasure{TA})(p::TA, ::Val{:Support}, i) where TA
    if !isnothing(m.xform) && all(p .== m.xform.p_real)
        return (m.xform.supps[i],)
    end
    supps, wts = m.μ.transform(p)
    m.xform = MemoizedTransform(p, supps, wts)
    return (m.xform.supps[i],)
end 
function (m::MemoizingCanonicalMeasure{TA})(p::TA, ::Val{:Weight}, i) where TA
    if !isnothing(m.xform) && all(p .== m.xform.p_real)
        return (m.xform.wts[i],)
    end
    supps, wts = m.μ.transform(p)
    m.xform = MemoizedTransform(p, supps, wts)
    return (m.xform.wts[i],)
end 
function winklerized_exp(f, μ::CanonicalDiracMeasure)
    nd = length(μ.p)
    mem = MemoizingCanonicalMeasure(μ)
    
    return sum(
        f(mem(Symbolics.Arr(μ.p), Val{:Support}(), i)[1]) * 
            mem(Symbolics.Arr(μ.p), Val{:Weight}(), i)[1] for (i,s) ∈ enumerate(μ.p))
end

winklerize(expr, s::SymbolicMeasure, μ::Measure) = 
    simplify(expr, (@rule (~f::(f->f isa 𝔼))(~a,s) => winklerized_exp((args) -> substitute(~a, Symbolics.scalarize(s.vars .=> args)), μ)))

function expand_exp(expr, s::SymbolicMeasure, μ::Measure)
    return [winklerize(expr, s, μ)]
end
function expand_exp(vdp::Symbolics.VarDomainPairing, s::SymbolicMeasure, μ::Measure)
    @assert length(vdp.variables) == 1
    domain = vdp.domain
    return [domain.left ≲ winklerize(vdp.variables, s, μ), winklerize(vdp.variables, s, μ) ≲ domain.right]
end

function extract_deps(cstr::Equation)
    return unique(get_variables(cstr))
end
function extract_deps(cstr::Symbolics.VarDomainPairing)
    return unique(get_variables(cstr.variables))
end

function countdeps(constraints, m)
    appearances = extract_deps.(constraints)
    @show appearances
    dep_N = Dict{Any,Int}()
    for deptuple in m.dep
        pred(sym) = any(isequal(sym), deptuple)
        dep_N[deptuple] = sum(any.((pred,), appearances))+1
    end
    return dep_N
end

function canonical_momentize(cstrs, deptuple)
    @show cstrs
    if length(deptuple) > 1 
        return nothing, cstrs # would require solving the roots of a multidimensional polynomial
    end
    var = deptuple[1]
    if !hasbounds(var)
        return nothing, cstrs
    end
    flag = Ref(false)
    function indicator(ex)
        flag[] = true 
        ex 
    end
    has𝔼 = []
    has_floating_x = []
    issympow(exp) = let ex = Symbolics.unwrap(exp); 
        iscall(ex) && operation(ex) == ^ end
    if !all(c->c isa Equation, cstrs)
        return nothing, cstrs
    end
    for cstr in cstrs
        @variables placeholder
        flag[] = false
        mex = simplify(cstr, @rule (~f::(f->f isa 𝔼))($var, ~u) => indicator(placeholder))
        mex2 = simplify(cstr.lhs, @rule (~f::(f->f isa 𝔼))(~v::issympow, ~u) => indicator(~v))
        push!(has𝔼, flag[])
        flag[] = false
        simplify(mex2, @rule var => indicator(var))
        push!(has_floating_x, flag[])
        flag[] = false
    end
    if !all((!).(has𝔼) .| ((!).(has_floating_x)))
        return nothing, cstrs
    end
    if !all(rhs -> rhs isa Float64, map(c->c.rhs, cstrs))
        return nothing, cstrs
    end
    # the constraints passed canonical momentization's requirements
    moments = Int[]
    function add_moment(ex, power) # I hate this
        if power isa Int
            push!(moments, power)
        else
            ex = Symbolics.unwrap(power)
            if iscall(ex) && operation(ex) == ^
                push!(moments, arguments(ex)[2])
            end
        end
        ex
    end
    for cstr in cstrs 
        @variables placeholder
        simplify(cstr, @rule (~f::(f->f isa 𝔼))($var, ~u) => add_moment(placeholder, 1))
        simplify(cstr, @rule (~f::(f->f isa 𝔼))(~v::issympow, ~u) => add_moment(placeholder, ~v))
    end
    md = Dict{Int, Any}(moments .=> map(c->c.rhs, cstrs))
    nm = maximum(keys(md))
    moment_seq = getindex.((md,), 1:nm)
    rms = RawMomentSequence(moment_seq)
    (lb, ub) = getbounds(var)
    transform = DiscreteMeasureTransform(rms, lb, ub)
    
    p = gensym("p")
    pis = [(@variables ($(Symbol(string(p) * string(i)))), [bounds=(0.0,1.0)])[1] for i=1:nm+1]
    return CanonicalDiracMeasure(transform, pis), []
end

# if every mention is in expectation of x^k and x is independent of everything else then enable CANONICAL MOMEEEEENNNNTSSSSSSSSS!!!!!
function expand_ouq(s::OUQSystem; name, enable_canonical_moments=true)
    cstrs = s.admissible.cstrs
    dep_N = countdeps(cstrs, s.admissible.measure)
    @show dep_N

    cstrs, wm = winklerize_measure(cstrs, s.admissible.measure, dep_N; enable_canonical_moments)
    symbolic_measure = product_measure(wm)
    winklerized_cstrs = Symbolics.scalarize.(reduce(vcat, map(c->expand_exp(c, s.admissible.measure, symbolic_measure), cstrs); init=[]))
    vars = sort(unique(vcat(reduce(vcat, get_variables.(winklerized_cstrs); init=[]), reduce(vcat, reduce(vcat, Symbolics.scalarize.(get_variables.(weights(symbolic_measure))))))); by=Symbol)
    return OptimizationSystem(-first(expand_exp(s.objective, s.admissible.measure, symbolic_measure)), vars, [];
        constraints=Union{Equation, Inequality}[
            #Symbolics.scalarize(sum(weights(symbolic_measure))) ~ 1;
            weight_constraint(wm);
            winklerized_cstrs
        ], name=name)
end
