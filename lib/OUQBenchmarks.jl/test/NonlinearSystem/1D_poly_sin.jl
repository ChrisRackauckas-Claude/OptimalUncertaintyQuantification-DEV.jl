# Documentation example from: https://juliaintervals.github.io/TaylorModels.jl/latest/
using TaylorModels

f(x) = x*(x-1.1)*(x+2)*(x+2.2)*(x+2.5)*(x+3)*sin(1.7*x+0.5)
a =  -0.5 .. 1.0
x0 = mid(a)

tm6 = TaylorModel1(6, interval(x0), a) # Independent variable for Taylor models, order 6
ftm6 = f(tm6)

using Plots

plot(range(inf(a), stop=sup(a), length=1000), x->f(x), label="f(x)", lw=2, xaxis="x", yaxis="f(x)")
plot!(ftm6, label="6th order")

