using Plots
using IntervalArithmetic    

using McCormick

include("JetEngine_Problem.jl")

x1 = LinRange(-1, 1, 100)
x2 = LinRange(-1, 1, 100)

X = IntervalBox([-1, -1], [1, 1])

G_low(X, 4.0)

function get_cv_cc(f::Function, x, X)
    xMC = MC{1,NS}(x[1], X[1], 1)   # Differentiable relaxation for x
    yMC = MC{1,NS}(x[2], X[2], 2)   # Differentiable relaxation for y
    fMC = G_low([xMC, yMC], 4.0)           # Relax the function
    cv = fMC.cv                 # Convex relaxation
    cc = fMC.cc                 # Concave relaxation =#
    return (; cv, cc)
end

z_cv = [get_cv_cc(G_low, [x1[i], x2[j]], X).cv for i in 1:100, j in 1:100] 

for x in x1
    for y in x2
        xMC = MC{1,NS}(x, X[1], 1)   # Differentiable relaxation for x
        yMC = MC{1,NS}(y, X[2], 2)   # Differentiable relaxation for y
        fMC = G_low([xMC, yMC], 4.0)           # Relax the function
        cv = fMC.cv                 # Convex relaxation
        cc = fMC.cc                 # Concave relaxation =#
    end
end

z = [G_low([x1[i], x2[j]], 4.0) for i in 1:100, j in 1:100]

#z2 = [G_low([x1[i], 1.2], 4.0) for i in 1:100]
#plot(x1, z2)

x1_orig = unnormalize_x1.(x1)
x2_orig = unnormalize_x2.(x2)


Plots.surface(x1_orig, x2_orig, z; title = "Taylor Model at t = 4.0", xlabel = "initial x1", ylabel = "initial x2")

Plots.surface(x1_orig, x2_orig, z_cv; title = "McCormick relaxation of Taylor Model at t = 4.0", xlabel = "initial x1", ylabel = "initial x2")

#= plot!(camera = (20., 20.))

for i in LinRange(1, 90, 10)
    for j in LinRange(1, 90, 10)
        plot!(camera = (i, j), title = "$i $j") |> display  # azimuth, elevation angles in degrees
    end
end
 =#
heatmap(x1_orig, x2_orig, z)