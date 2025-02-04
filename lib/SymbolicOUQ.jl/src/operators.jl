import Symbolics: Operator, Term, Num, symtype, value
using SymbolicUtils

struct 𝔼_ <: Operator end

const 𝔼 = 𝔼_() # To get same object

(::𝔼_)(x) = Term{symtype(x)}(𝔼, Any[x])
(::𝔼_)(x::Num) = Num(𝔼(value(x)))

SymbolicUtils.promote_symtype(::𝔼_, x) = x
Base.nameof(::𝔼_) = :𝔼
SymbolicUtils.isbinop(::𝔼_) = false


struct ℙ_ <: Operator end

const ℙ = ℙ_() # To get same object

(::ℙ_)(x) = Term{symtype(x)}(ℙ, Any[x])
(::ℙ_)(x::Num) = Num(ℙ(value(x)))

SymbolicUtils.promote_symtype(::ℙ_, x) = x
Base.nameof(::ℙ_) = :ℙ
SymbolicUtils.isbinop(::ℙ_) = false
