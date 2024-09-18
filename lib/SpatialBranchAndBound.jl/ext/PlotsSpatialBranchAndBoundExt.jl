# Primarily to plot 1D and 2D functions for demo purposes
using Plots

function plot_f(prob, host_set, num_points)
    @assert length(prob.u0) == 1 
    x = LinRange(inf(host_set[1]), sup(host_set[1]), num_points)
    f = [prob.f([x[i]], prob.p) for i in 1:num_points]
    plot(x, f, label="1D plot")
end

function plot_f(f::Function, host_set, num_points)
    @assert length(host_set) == 1
    x = LinRange(inf(host_set[1]), sup(host_set[1]), num_points)
    f = [f([x[i]]) for i in 1:num_points]
    plot(x, f, label="1D plot")
end