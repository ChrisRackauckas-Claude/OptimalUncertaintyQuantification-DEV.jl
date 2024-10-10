struct 𝔼 <: Symbolics.Operator 
end
(D::𝔼)(x, μ) = Symbolics.Term{Symbolics.symtype(x)}(D, Any[x, μ])
(D::𝔼)(x::Num, μ::Num) = Num(D(Symbolics.value(x), Symbolics.value(μ)))
SymbolicUtils.promote_symtype(::𝔼, x, μ) = x
Base.nameof(::𝔼) = :𝔼
SymbolicUtils.isbinop(::𝔼) = false
𝔼(x, μ) = 𝔼()(x, μ)
