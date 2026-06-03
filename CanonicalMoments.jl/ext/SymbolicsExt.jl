module SymbolicsExt
using Symbolics
import Symbolics: unwrap, wrap
using CanonicalMoments
using LinearAlgebra

@register_array_symbolic (alg::CanonicalMoments.EigvalSupportAlg)(M::AbstractMatrix{<:Real}) begin
    size = (size(M)[1],)
    eltype = eltype(M)
end

@register_array_symbolic (alg::CanonicalMoments.EigvecWeightAlg)(M::AbstractMatrix{<:Real}) begin
    size = size(M)
    eltype = eltype(M)
end

@register_array_symbolic (alg::CanonicalMoments.EigvecWeightAlg)(
    M::AbstractMatrix{<:Real},
    λ::AbstractVector{<:Real},
) begin
    size = size(M)
    eltype = eltype(M)
end

#= @register_array_symbolic (alg::CanonicalMoments.EigvecWeightAlg)(
    M::AbstractMatrix{<:Real},
    λ::AbstractMatrix{<:Real},
) begin
    size = size(M)
    eltype = eltype(M)
end false =#

function CanonicalMoments._companion_matrix(B::Vector{Num}, C::Vector{Num})
    dv = -B
    n  = length(B)
    ev = sqrt.(C[2:end])

    shape = SymbolicUtils.ShapeVecT((1:n, 1:n))
    _comp_mat_unwrapped = Symbolics.STerm(SymTridiagonal, [unwrap.(dv), unwrap.(ev)]; type  = AbstractMatrix{Real}, shape)
#=     _comp_mat_unwrapped = Symbolics.term(
        SymTridiagonal,
        unwrap.(dv),
        unwrap.(ev);
        type  = AbstractMatrix{Real},
        shape,
    ) =#
    wrap(_comp_mat_unwrapped)
end

end
