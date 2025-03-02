using CanonicalMoments
using OrderedCollections
using ModelingToolkit

import SymbolicUtils.Rewriters: Chain
import Symbolics: wrap
import CanonicalMoments: RawMomentSequence


using SymbolicOUQ
exportall(SymbolicOUQ)

function get_raw_moment_order(equation::Union{Equation, Inequality}, random_variable::Num)
    remove_expectation_rule = @rule 𝔼(~f) => ~f
    extract_moment_rule = @rule ^(~base, ~exponent) => ~exponent
    combined_rule = Chain([remove_expectation_rule, extract_moment_rule])
    _eq = simplify(equation, combined_rule)
    if Symbolics.wrap(_eq.lhs) === random_var
        return 1
    end
    order = _eq.lhs
    if !isa(order, Int64)
        error("Equation $(equation) is not a raw moment equation of the form: 𝔼(Q^n) ~ <Float64> where n is an Integer")
    end
    return order
end

function CanonicalMoments.RawMomentSequence(random_var_group::Symbol, constraints::Vector{Union{Equation, Inequality}})
    length(admissible_set.random_variable_map[random_var_group]) == 1 || error("Group is not independent, cannot use canonical moments")
    random_var = only(admissible_set.random_variable_map[random_var_group])
    num_group_cons = length(constraints)
    raw_moment_sequence = fill(NaN, num_group_cons)
    for (i, constraint) in enumerate(constraints)
        raw_moment_sequence[get_raw_moment_order(constraint, random_var)] = constraint.rhs
    end
    !any(isnan, raw_moment_sequence) || error("Raw moments have holes")
    return raw_moment_sequence
end




for constraint in admissible_set.constraints
end


constraint1 = admissible_set.constraints[1]
constraint2 = admissible_set.constraints[5]

function add_raw_moment(constraint::Union{Equation, Inequality})
end

raw_moment_sequence_dict = Dict{Int64, Float64}()

using Symbolics, SymbolicUtils
arguments(constraint.lhs)

reduction_data = ouq_sys.reduction_data
constraints_map = reduction_data.constraints_map

# For canonical moments, constraints map should have addictional checks. 
# Also less flexible, should instead be a field that takes in the 
# AbstractReductionAlgorithm 

constraint1 = 𝔼(Q) + 22.0 ~ 1320.42
constraint2 = 𝔼(Q^2) ~ 2.1632e6

lhs = constraint1.lhs
lhs2 = constraint2.lhs



moment_f = simplify(lhs, extract_moment_f_rule)
moment_f2 = simplify(constraint2, extract_moment_f_rule)


constraints_raw_moments_map = OrderedDict{Symbol, RawMomentSequence}()





# First group without checks: 
constraints_map = create_constraints_map(admissible_set)
k = :_Q
v = constraints_map[k]

# Check that the group is independent: // Probably just continue: 
length(admissible_set.random_variable_map[k]) == 1 || error("Group is not independent, cannot use canonical moments")

num_group_cons = length(v)
raw_moment_sequence = fill(NaN, num_group_cons)
#raw_moment_sequence = Vector{Float64}(undef, num_group_cons)

get_raw_moment_order(constraint2)
get_raw_moment_order(constraint1)

random_var = only(admissible_set.random_variable_map[k])
for i in 1:num_group_cons
    raw_moment_sequence[get_raw_moment_order(v[i], random_var)] = v[i].rhs
end

!any(isnan, raw_moment_sequence) || error("Raw moments have holes")








i = 1
equation = v[i]
random_var = only(admissible_set.random_variable_map[k])
remove_expectation_rule = @rule 𝔼(~f) => ~f
extract_moment_rule = @rule ^(~base, ~exponent) => ~exponent
combined_rule = Chain([remove_expectation_rule, extract_moment_rule])
_eq = simplify(equation, combined_rule)
if Symbolics.wrap(_eq.lhs) === random_var
    return 1
end
order = _eq.lhs
if !isa(order, Int64)
    error("Equation $(equation) is not a raw moment equation of the form: 𝔼(Q^n) ~ <Float64> where n is an Integer")
end
return order



make_pow_1 = @rule ~f => ~f ^ 1.0
_eq4 = simplify(eq2, make_pow_1)
Symbolics.isvariable(eq4.lhs)

_eq5 = simplify(_eq4, grok_3)

grok_3 = @rule ^(~base, ~exponent) => ~exponent
_eq3 = simplify(eq2, grok_3)

eq3 = (eq2.lhs)^2 ~ eq2.rhs
_eq3 = simplify(eq3, grok_3)


i = 1
raw_moment_sequence[get_raw_moment_order(v[i])] = v[i].rhs

equation = v[i]
extract_moment_f_rule = @rule 𝔼(~f) => ~f
eq2 = simplify(equation, extract_moment_f_rule)
extract_order_rule_2 = @rule (~f)^(~n) => ~n
_eq3 = simplify(eq2, extract_order_rule_2)

extract_order_rule = @rule 𝔼((~f)^(~n)) => ~n

_eq = simplify(equation, extract_order_rule)
order = arguments(_eq.lhs)[2]
if !isa(order, Int64)
    error("Equation $(equation) is not a raw moment equation of the form: 𝔼(Q^n) ~ <Float64> where n is an Integer")
end
return order

struct StengerCanonicalMoments2 <: AbstractReductionAlgorithm
    constraints_raw_moments_map::OrderedDict{Symbol, RawMomentSequence}()
end






