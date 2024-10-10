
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
weights(j::JointMeasure) = reduce(vcat, weights.(j.measures))
weights(d::DiracMeasure) = d.weight
supports(j::JointMeasure) = reduce(vcat, supports.(j.measures))
supports(d::DiracMeasure) = d.support

function _build_submeasure(vars::Vector, tup::Tuple, N::Int)
    for v in tup 
        @assert any(isequal(v), vars)
    end
    dim = length(tup)
    s = gensym("s")
    if dim == 1 
        var = tup[1]
        bds = getbounds(var)
        supports = (@variables ($s)[1:N], [bounds=bds])[1]
    else
        supports = [[let si=gensym(name(v)); bds=getbounds(v); (@variables ($si), [bounds=bds])[1] end for v ∈ tup] for i=1:N]
    end
    w = gensym("w")
    weights = (@variables ($w)[1:N])[1]

    return DiracMeasure(supports, weights)
end

function winklerize_measure(s::SymbolicMeasure, N::Int)
    # todo: check nonoverlapping
    dep_structure = dependency_structure(s)
    if length(dep_structure) == 1
        return _build_submeasure(vars(s), dep_structure[1], N)
    end
    return JointMeasure(([_build_submeasure(vars(s), dep, N) for dep in dep_structure]..., ))
end

function _winklerized_exp(μ::JointMeasure, i)
    return reduce(vcat, _winklerized_exp(m, i) for m ∈ μ.measures)
end
function _winklerized_exp(μ::DiracMeasure, i)
    if length(size(μ.support)) > 1
        return Symbolics.scalarize(μ.support[i] .* μ.weight[i])
    else 
        return Symbolics.scalarize(μ.support[i] .* μ.weight[i])
    end
end
function winklerized_exp(f, μ)
    return sum(f(_winklerized_exp(μ, i)...,) for (i,s) ∈ enumerate(eachrow(μ.support)))
end

winklerize(expr, s::SymbolicMeasure, μ::Measure) = 
    simplify(expr, (@rule (~f::(f->f isa 𝔼))(~a,s) => winklerized_exp((args) -> substitute(~a, s.vars .=> args), μ)))

function expand_exp(expr, s::SymbolicMeasure, μ::Measure)
    return [winklerize(expr, s, μ)]
end
function expand_exp(vdp::Symbolics.VarDomainPairing, s::SymbolicMeasure, μ::Measure)
    @assert length(vdp.variables) == 1
    domain = vdp.domain
    return [domain.left ≲ winklerize(vdp.variables, s, μ), winklerize(vdp.variables, s, μ) ≲ domain.right]
end

function expand_ouq(s::OUQSystem; name)
    cstrs = s.admissible.cstrs
    N = length(cstrs) + 1 # TODO preprocess cstrs
    symbolic_measure = winklerize_measure(s.admissible.measure, N)
    vars = [weights(symbolic_measure); supports(symbolic_measure)]
    return OptimizationSystem(-first(expand_exp(s.objective, s.admissible.measure, symbolic_measure)), vars, [];
        constraints=[
            Symbolics.scalarize(sum(weights(symbolic_measure))) ~ 1;
            reduce(vcat, map(c->expand_exp(c, s.admissible.measure, symbolic_measure), s.admissible.cstrs))
        ], name=name)
end

