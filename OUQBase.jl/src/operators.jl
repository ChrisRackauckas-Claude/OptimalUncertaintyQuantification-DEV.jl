import Symbolics: Num, value
import SymbolicUtils: Operator, symtype

"""
    𝔼_

Callable symbolic operator type used to construct expectation expressions.

The public singleton `𝔼` is the normal interface. `𝔼_` is exported for code
that needs to dispatch on the operator type; call an instance with a symbolic
expression to construct an expectation term.

# Examples

```julia
using OUQBase
using Symbolics: @variables
@variables x
𝔼_()(x)
```

# Returns

A symbolic expectation term when called with a symbolic expression.
"""
struct 𝔼_ <: Operator end

"""
    𝔼

Symbolic expectation operator. Wraps a `Symbolics` expression `x` so that `𝔼(x)`
denotes the expectation of `x` with respect to the measure induced by the random
variables it contains. Typed `\\bbE` in the REPL.
"""
const 𝔼 = 𝔼_() # To get same object

# Construct OUQ operator terms with Symbolics' configured vartype. In Symbolics v7,
# the term type parameter is the symbolic variant, while `type` carries the value type.
(::𝔼_)(x) = Symbolics.term(
    𝔼,
    x;
    vartype = SymbolicUtils.vartype(value(x)),
    type = symtype(x),
    shape = SymbolicUtils.shape(x),
)
(::𝔼_)(x::Num) = Num(𝔼(value(x)))

Base.nameof(::𝔼_) = :𝔼
SymbolicUtils.isbinop(::𝔼_) = false

struct ℙ_ <: Operator end

"""
    ℙ

Symbolic probability operator. `ℙ(condition)` denotes the probability of a
condition expressed as a `Symbolics` `Equation` or `Inequality` over the random
variables of the OUQ problem. Typed `\\bbP` in the REPL.
"""
const ℙ = ℙ_() # To get same object

# Probability expressions evaluate to scalar real values even when their condition
# contains symbolic equations or inequalities.
(::ℙ_)(x) = Symbolics.term(
    ℙ,
    x;
    vartype = SymbolicUtils.vartype(value(x)),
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
