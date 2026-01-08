#= import CanonicalMoments

function root_helper(l, u, coeffs)
    real.(CanonicalMoments.poly_roots(convert(Vector{Float64}, coeffs), l, u))
end
@register_array_symbolic root_helper(l::AbstractFloat, u::AbstractFloat, coeffs::AbstractArray) begin
    size = length(coeffs) - 1
    eltype = typeof(u)
end

function arr_substitute(expr, dict; fold=true)
    haskey(dict, expr) && return dict[expr]
    if iscall(expr)
        op = arr_substitute(operation(expr), dict; fold=fold)
        if fold
            canfold = !(op isa SymbolicUtils.Symbolic)
            args = map(arguments(expr)) do x
                x′ = arr_substitute(x, dict; fold=fold)
                canfold = canfold && !(x′ isa SymbolicUtils.Symbolic)
                x′
            end
            canfold && return op(args...)
            args
        else
            args = map(x->arr_substitute(x, dict, fold=fold), arguments(expr))
        end

        Symbolics.maketerm(typeof(expr),
                 op,
                 args,
                 Symbolics.metadata(expr))
    elseif expr isa Symbolics.Arr
        return arr_substitute(expr.value, dict; fold=fold)
    elseif expr isa AbstractArray
        res = []
        for e in expr
            push!(res, arr_substitute(e, dict; fold=fold))
        end
        return res
    else
        expr
    end
end


@variables Q,  [bounds = (160.0, 3580.)]
Qcnstrs = (1320.42, 2.1632e6)
Qn = length(Qcnstrs) + 1
@variables Qfree[1:Qn]

Qp = CanonicalMoments.moments_to_canonical(getbounds(Q)..., Qcnstrs, Qfree)
Qpoly = CanonicalMoments.make_poly(getbounds(Q)..., Qp)
Qx = root_helper(getbounds(Q)..., Qpoly.coeffs) =#
