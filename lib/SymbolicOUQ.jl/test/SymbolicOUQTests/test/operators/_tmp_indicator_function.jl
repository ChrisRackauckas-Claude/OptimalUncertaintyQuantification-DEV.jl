using Symbolics, ModelingToolkit
using SymbolicOUQ
using Test
using DomainSets
import Symbolics: unwrap

rand_vars = @random_variables begin
    Independent(H, bounds = (160.0, 3580.0))
end

objective = 𝟙(H > 1000.0)

obj_vars = get_variables(objective)
obj_args = only(arguments(unwrap(objective)))

condition_f =
    (x) -> substitute(only(arguments(unwrap(objective))), Dict(only(obj_vars) => x))
domain_obj = IndicatorFunction{Float64}(condition_f)

_is_in_domain(val, domain) = val ∈ domain

@variables x
@register_symbolic _is_in_domain(x, domain::Domain)

substituted_check = substitute(_is_in_domain(x, domain_obj), Dict(x => 1010.0))



condition = a -> a > 1000.0

"""
    indicator(x, subset)

Given an arbitrary set X, and a subset A ⊆ X, the indicator function of A, 𝟙_A: X -> {0,1} is defined as:

    1 if x ∈ A
    0 if x ∉ A

This function returns the indicator function of the set A.
"""
function indicator(x, subset::DomainSets.Domain)

end

d = IndicatorFunction{Float64}(condition)


#d = IndicatorFunction{Float64}( _h ->  _h > 1000.0)

#0.5 in d

#unit_ball = UnitBall(1)

@variables x


symbolic_check = _is_in_domain(x, d)

#subs = Dict(x => [0.5])
subs = Dict(x => 250.0)
substituted_check = substitute(symbolic_check, subs)

############################
# Trial 2 : 
using Symbolics, ModelingToolkit
using SymbolicOUQ
using Test
using DomainSets
import Symbolics: unwrap

@variables x
D = UnitBall(2)

_is_in_domain(val, domain::Domain) = Int(val ∈ domain)# ? 1.0 : 0.0
@register_symbolic _is_in_domain(x, domain::Domain)
substitute(_is_in_domain(x, D), Dict(x => [0.5, 0.5]))

indicator_function = IndicatorFunction{Float64}(condition)
