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
μ = measure(random_variables; independent_vars = Set(a,b))

# Specify the information constraints: 
constraints = [
    𝔼(a) ~ 0.0
    𝔼(b) ~ 0.0
    𝔼(c) ~ 10.0
    𝔼(d) ~ -20.0
]