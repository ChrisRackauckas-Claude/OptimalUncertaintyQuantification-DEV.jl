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

condition_f_exact_vec(x_val) = Float64.(Symbolics.evaluate(condition, Dict([x] .=> x_val)))
grad_f_exact_vec(x_val) = ForwardDiff.gradient(condition_f_exact_vec, x_val)

grad_f_exact_vec(x_val_vec[50])

x_val_range = range(-5, 5, length = 100)
x_val_vec = collect.(x_val_range)


plot(x_val_range, condition_f_exact_vec.(x_val_vec), label = "exact")
plot(x_val_range, grad_f_exact_vec.(x_val_vec)[1], label = "gradient")









