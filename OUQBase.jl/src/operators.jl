import Symbolics: Operator, Num, symtype, value
using SymbolicUtils

struct 𝔼_ <: Operator end

const 𝔼 = 𝔼_() # To get same object

# Construct OUQ operator terms with Symbolics' configured vartype. In Symbolics v7,
# the term type parameter is the symbolic variant, while `type` carries the value type.
(::𝔼_)(x) = Symbolics.term(
    𝔼,
    x;
    vartype = Symbolics.VartypeT,
    type = symtype(x),
    shape = SymbolicUtils.shape(x),
)
(::𝔼_)(x::Num) = Num(𝔼(value(x)))

Base.nameof(::𝔼_) = :𝔼
SymbolicUtils.isbinop(::𝔼_) = false

struct ℙ_ <: Operator end

const ℙ = ℙ_() # To get same object

# Probability expressions evaluate to scalar real values even when their condition
# contains symbolic equations or inequalities.
(::ℙ_)(x) = Symbolics.term(
    ℙ,
    x;
    vartype = Symbolics.VartypeT,
    type = Real,
    shape = SymbolicUtils.ShapeVecT(),
)
(::ℙ_)(x::Num) = Num(ℙ(value(x)))

Base.nameof(::ℙ_) = :ℙ
SymbolicUtils.isbinop(::ℙ_) = false

# Symbolics v7 requires the following since Operator is now atomic by default: 
# This custom function should be used in get_variables/get_variables!/search_variables/search_variables!
# with the `is_atomic` keyword. 
function ouq_is_atomic(ex)
    # Override: 𝔼/ℙ are NOT atomic — recurse into them
    if SymbolicUtils.iscall(ex) &&
       SymbolicUtils.operation(ex) isa Union{𝔼_, ℙ_}
        return false
    end
    # Everyone else: defer to the default
    return SymbolicUtils.default_is_atomic(ex)
end

function ouq_substitute_filter(ex)
    # Override: 𝔼/ℙ — DO recurse
    if SymbolicUtils.iscall(ex) &&
       SymbolicUtils.operation(ex) isa Union{𝔼_, ℙ_}
        return true
    end
    # Everyone else: default
    return SymbolicUtils.default_substitute_filter(ex)
end

#=
Note: The following idea doesn't work: one should not store the argument in the functor.
 Since P is also used to store a condition, it should not be a singleton.
We may want to have multiple P expressions each with their own condition.
This makes rule matching harder, we need to test all operators whose type is P.
struct ℙ <: Operator
    condition::Union{Equation, Inequality} #Can we have a vector{Equation} here
    ℙ(condition) = new(condition)
end
=#

# Indicator function
#= struct 𝟙_ <: Operator end

const 𝟙 = 𝟙_() # To get same object

(::𝟙_)(x) = Term{symtype(x)}(𝟙, Any[x])
(::𝟙_)(x::Num) = Num(𝟙(value(x)))

SymbolicUtils.promote_symtype(::𝟙_, x) = x
Base.nameof(::𝟙_) = :𝟙
SymbolicUtils.isbinop(::𝟙_) = false
 =#
