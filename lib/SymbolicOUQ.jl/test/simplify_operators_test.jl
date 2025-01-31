using SymbolicOUQ
using Test
using Symbolics, ModelingToolkit

# Simplify expressions: 
#= rand_vars = @random_variables begin
    Independent(θ)
end =#

@variables θ
e1 = 𝔼(θ) 

@test Symbolics.symtype(θ) == Real
@test Symbolics.symtype(e1) == Real

# Term re-writing: 
expectation_rule = @rule (~f::(f->f isa typeof(𝔼)))(~x) => ~x

e1_rewritten = expectation_rule(e1)

expectation_rule_2 = @rule 𝔼(~x) => ~x

e1_rewritten_2 = expectation_rule_2(e1)

expectation_rule_3 = @rule (~f::𝔼)(~x) => ~x

e1_rewritten_3 = expectation_rule_3(e1)



# Simplify constraints: 
c1 = 𝔼(θ,μ) ≤ 1 -> winklerized_cst 

winklerize(c1::Equation, admissible)
 concrete_measure =construct_concrete_measure(admissible) # allocates for weights and supps
 simplify(c1, concrete_measure) # removes Ex and Prob operators, calls product measure
return winklerized Equation

winklerize(c1::Equation, admissible)
 N = countdeps(c1, admissible)
 winklerize(c1, N)
 return winklerized Equation
end

winklerize(c1::Equation, N::Int)
 simplify(c1, N) # use symbolic rule
 returns Equation 
end

winklerize(admissible)
 return Union{DiscreteMeasure, ProductDiscreteMeasure}
end

# Symbolic rule: 

(@rule (~f::(f->f isa 𝔼))(~a,s) => expectation(f, concrete_measure))


construct_concrete_measure(admissible)::Union{DiscreteMeasure, ProductDiscreteMeasure}

winklerize(admissible)
concrete_measure =construct_concrete_measure(admissible) 
winklerized_cstrs = []
for c in admissible.cstrs
    winklerize(c1::Equation, admissible)
    #push!(winklerized_cstrs, (@rule (~f::(f->f isa 𝔼))(~a,s) => expectation(f, concrete_measure)))
end
    winklerized_cstrs

end

eqn(dependent_measure) -> ProductDiscreteMeasure -> product_measure

eqn(independent_measure) 