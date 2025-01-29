using SymbolicOUQ
using Test
using Symbolics, ModelingToolkit

# Declare the random variables:
random_variables = Symbolics.@variables begin 
    a, [bounds = (-1.0, 1.0)]#, independent = true]
    b, [bounds = (-10.0, 10.0)]
    c, [bounds = (5.0, 15.0)]
    d, [bounds = (-40.0, 1.0)]
end



# Specify the symbolic measure: This indicates if any random variables are independent, and reads similar to the math notation
@named μ = SymbolicMeasure(random_variables; all_dependent = true)
@named μ2 = SymbolicMeasure(random_variables; dependent = [(a,b)])

@named μ3 = SymbolicMeasure(random_variables; independent = [(a,b)])

SymbolicMeasure([a])
SymbolicMeasure([b,c])
SymbolicMeasure([d])

IndependentRandomVariable 
    name = :_ab
    randomvariables = [b,c]
end

random_variables_vec = begin
    @named a = IndependentRandomVariable(a, bounds) 
    @named bc = IndependentRandomVariable([b,c]) # Parameterize on Vector vs Scalar
    @named d = IndependentRandomVariable(d)
end

random_variables_vec = begin
    IndependentRandomVariable(a, bounds) 
    IndependentRandomVariable([b,c]) # Parameterize on Vector vs Scalar
    IndependentRandomVariable(d)
end

constraints = [
    𝔼(b) ~ 0.0 # Only need DM(bc) => bc has 6 supports 
    𝔼(c) ~ 0.0 # Only need DM(bc) => bc has 6 supports 
    𝔼(bc) ~ 0.0 # Only need DM(bc) => bc has 6 supports 
    𝔼(a) ~ 0.0 # Only need DM(a) => a has 4 supports 
    𝔼(ab) ~ 0.0 # Need PDM of DM(a) and DM(bc)           
    𝔼(d) ~ 0.0 # Need DM(d)
    𝔼(abcd) ~ 0.0 # Need PDM of DM(a), DM(bc), and DM(d)
]


constraints = [
    𝔼(b, μ) ~ 0.0 # Only need DM(bc) => bc has 6 supports 
    𝔼(c, μ) ~ 0.0 # Only need DM(bc) => bc has 6 supports 
    𝔼(bc, μ) ~ 0.0 # Only need DM(bc) => bc has 6 supports 
    𝔼(a, μ) ~ 0.0 # Only need DM(a) => a has 4 supports 
    𝔼(ab, μ) ~ 0.0 # Need PDM of DM(a) and DM(bc)           
    𝔼(d, μ) ~ 0.0 # Need DM(d)
    𝔼(abcd, μ) ~ 0.0 # Need PDM of DM(a), DM(bc), and DM(d)
]
N = 2, 3 supports for bc

# rows are supports, columns are random variables
x [
 [b1, c1],
 [b2, c2],
 [b3, c3]
]

rows = nsupport b, cols = nsupport c
x = [

]

bc_x 



:_ab
:_cd


# Specify the information constraints: 
constraints = [
    𝔼(a, μ) ~ 0.0
    𝔼(b, μ) ~ 0.0
    𝔼(c, μ) ~ 10.0
    𝔼(d, μ) ~ -20.0
]

admissible_set = AdmissibleSet(random_variables_vec, constraints)