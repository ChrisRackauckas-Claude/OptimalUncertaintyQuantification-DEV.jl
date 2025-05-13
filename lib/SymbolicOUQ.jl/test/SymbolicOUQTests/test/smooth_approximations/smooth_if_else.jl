using Symbolics, ModelingToolkit
using SymbolicOUQ
using Test 
using SmoothApproximations
using ForwardDiff
using Plots

# 1D example: 
@variables x

# g(x) = x² . Condition is g(x) \in [2, ∞)
condition = x*x ≲ 2.0

condition_f_exact(x_val) = Symbolics.evaluate(condition, Dict(x => x_val))

x_val = range(-5, 5, length = 100)
plot(x_val, condition_f_exact.(x_val), label = "exact")







