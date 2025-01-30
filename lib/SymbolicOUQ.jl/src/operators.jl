struct 𝔼 <: Symbolics.Operator 
end

(o::𝔼)(x) = Symbolics.Term{Symbolics.symtype(x)}(o, Any[x])
(o::𝔼)(x::Num) = Num(o(Symbolics.value(x)))

SymbolicUtils.promote_symtype(::𝔼, x) = x
Base.nameof(::𝔼) = :𝔼
SymbolicUtils.isbinop(::𝔼) = false
𝔼(x) = 𝔼()(x)
