import Symbolics: Operator, Term, Num, symtype, value
using SymbolicUtils

struct 𝔼_ <: Operator end

const 𝔼 = 𝔼_() # To get same object

(::𝔼_)(x) = Term{symtype(x)}(𝔼, Any[x])
(::𝔼_)(x::Num) = Num(𝔼(value(x)))

SymbolicUtils.promote_symtype(::𝔼_, x) = x
Base.nameof(::𝔼_) = :𝔼
SymbolicUtils.isbinop(::𝔼_) = false
