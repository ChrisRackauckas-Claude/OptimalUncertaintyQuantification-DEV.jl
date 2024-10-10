struct 𝔼x <: Symbolics.Operator 
end
(D::𝔼x)(x, μ) = Term{Symbolics.symtype(x)}(D, Any[x, μ])
(D::𝔼x)(x::Num, μ::Num) = Num(D(Symbolics.value(x), Symbolics.value(μ)))
SymbolicUtils.promote_symtype(::𝔼x, x, μ) = x
Base.nameof(::𝔼x) = :𝔼x
SymbolicUtils.isbinop(::𝔼x) = false
𝔼x(x, μ) = 𝔼x()(x, μ)
