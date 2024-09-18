using IntervalArithmetic, Plots

# Simplified Kahan function
f(x) = log(abs(3*(1 - x) + 1))
X = interval(1.2, 1.5)

Y = f(X)

Xr = LinRange(1.2, 1.5, 10000)
plot(Xr, f.(Xr))

# %% AVM:
V1(x) = 3*(1 - x) + 1 # linear equality => convex
plot(Xr, V1.(Xr)) 
V1(X)

V2(x) = abs(x)
V2(V1(X))



V3(x) = log(x)
V3_cv(x) = log(1.2) + ((log(1.5) - log(1.2))/(1.5 - 1.2))*(x - 1.2) # Use secant approximation
V3(V2(V1(X)))

plot(Xr, V2.(Xr), label="V 2")
plot!(Xr, V2_cv.(Xr), label="V2_cv")


# %% McCormick: 
using McCormick
x_pt = 1.4
xMC = MC{1,NS}(x_pt, X, 1)

fMC = f(xMC)
cv = fMC.cv              # Convex relaxation
cc = fMC.cc              # Concave relaxation
cvgrad = fMC.cv_grad     # Subgradient/gradient of convex relaxation
ccgrad = fMC.cc_grad     # Subgradient/gradient of concave relaxation
Iv = fMC.Intv            # Retrieve interval bounds of f(x) on Intv

xMC2 = MC{1,NS}(X)
fMC = f(xMC2)
cv = fMC.cv              # Convex relaxation
cc = fMC.cc              # Concave relaxation
cvgrad = fMC.cv_grad     # Subgradient/gradient of convex relaxation
ccgrad = fMC.cc_grad     # Subgradient/gradient of concave relaxation
Iv = fMC.Intv     

# %% AVM: 
using Plots
X = LinRange(1.2, 1.5, 100)

V1(x) = 3*(1 - x) + 1 # convex
plot(X, V1.(X)) 

V2(X) = abs(X)
plot(X, V2.(X))

V3(X) = log(X)
# Use secant approximation

V3_cv(X) = log(1.2) + ((log(1.5) - log(1.2))/(1.5 - 1.2))*(X - 1.2) 

plot(X, V3.(X), label="V3")
plot!(X, V3_cv.(X), label="V3_cv")

# Kahan simple: 
plot(X, V3.(V2.(V1.(X))))
plot!(X, V3_cv.(V2.(V1.(X))))



f_fac(X) = (1/80) * V3(V2(V1(X))) + X^2 + 1 
f_cv(X) = (1/80) * V3_cv(V2(V1(X))) + X^2 + 1

plot(X, f.(X))
plot(X, f_fac.(X))
plot!(X, f_cv.(X))