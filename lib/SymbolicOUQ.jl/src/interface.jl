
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
        supports = [[let si=gensym(Symbol(v)); bds=getbounds(v); (@variables ($si), [bounds=bds])[1] end for v ∈ tup] for i=1:N]
    end
    w = gensym("w")
    wis = (@variables ($w)[1:N-1], [bounds=(0.0,1.0)])[1]
    weights = [wis; 1-sum(wis)]

    return DiracMeasure(supports, weights)
end

function winklerize_measure(s::SymbolicMeasure, dep_N::Dict)
    # todo: check nonoverlapping
    dep_structure = dependency_structure(s)
    @show dep_structure
    if length(dep_structure) == 1
        return _build_submeasure(vars(s), dep_structure[1], dep_N[dep_structure[1]])
    end
    return JointMeasure(([_build_submeasure(vars(s), dep, dep_N[dep]) for dep in dep_structure]..., ))
end

weight_constraint(μ::DiracMeasure) = [sum(weights(μ)[1:end-1]) ≲ 1.0]
weight_constraint(μ::JointMeasure) = reduce(vcat, map(weight_constraint, μ.measures))


product_measure(μ::DiracMeasure) = μ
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

function countdeps(constraints, m)
    appearances = unique.(get_variables.(constraints))
    dep_N = Dict{Any,Int}()
    for deptuple in m.dep
        pred(sym) = any(isequal(sym), deptuple)
        dep_N[deptuple] = sum(any.((pred,), appearances))+1
    end
    return dep_N
end

function canonical_momentize(cstrs, m)
     for deptuple in m.dep 
        if length(deptuple) > 1 
            continue # would require solving the roots of a multidimensional polynomial
        end
        var = deptuple[1]
        flag = Ref(false)
        function indicator(ex)
            flag[] = true 
            ex 
        end
        has𝔼 = []
        has_floating_x = []
        for cstr in cstrs
            @variables placeholder
            @show var
            flag[] = false
            mex = simplify(cstr, @rule (~f::(f->f isa 𝔼))($var, ~u) => indicator(placeholder))
            mex2 = simplify(mex, @rule (~f::(f->f isa 𝔼))(var^~k, ~u) => indicator(placeholder))
            push!(has𝔼, flag[])
            flag[] = false
            simplify(mex2, @rule var => indicator(var))
            push!(has_floating_x, flag[])
            flag[] = false
        end
        if !all((!).(has𝔼) .| ((!).(has_floating_x)))
            continue
        end
        
     end
end

# if every mention is in expectation of x^k and x is independent of everything else then enable CANONICAL MOMEEEEENNNNTSSSSSSSSS!!!!!
function expand_ouq(s::OUQSystem; name)
    cstrs = s.admissible.cstrs
    dep_N = countdeps(cstrs, s.admissible.measure)
    cstrs = canonical_momentize(cstrs, s.admissible.measure)

    wm = winklerize_measure(s.admissible.measure, dep_N)
    symbolic_measure = product_measure(wm)
    winklerized_cstrs = Symbolics.scalarize.(reduce(vcat, map(c->expand_exp(c, s.admissible.measure, symbolic_measure), s.admissible.cstrs)))
    vars = sort(unique(reduce(vcat, get_variables.(winklerized_cstrs))); by=Symbol)
    return OptimizationSystem(-first(expand_exp(s.objective, s.admissible.measure, symbolic_measure)), vars, [];
        constraints=Union{Equation, Inequality}[
            #Symbolics.scalarize(sum(weights(symbolic_measure))) ~ 1;
            weight_constraint(wm);
            winklerized_cstrs
        ], name=name)
end
