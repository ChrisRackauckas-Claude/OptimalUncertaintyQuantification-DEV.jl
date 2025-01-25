using SymbolicOUQ
using Test
using Symbolics, ModelingToolkit

# Declare the random variables:
random_variables = Symbolics.@variables begin 
    a, [bounds = (-1.0, 1.0)]
    b, [bounds = (-10.0, 10.0)]
    c, [bounds = (5.0, 15.0)]
    d, [bounds = (-40.0, 1.0)]
end

# Specify the symbolic measure: This indicates if any random variables are independent, and reads similar to the math notation
@named μ = SymbolicMeasure(random_variables; all_dependent = true)

# Specify the information constraints: 
constraints = [
    𝔼(a, μ) ~ 0.0
    𝔼(b, μ) ~ 0.0
    𝔼(c, μ) ~ 10.0
    𝔼(d, μ) ~ -20.0
]

admissible_set = AdmissibleSet(μ, constraints)