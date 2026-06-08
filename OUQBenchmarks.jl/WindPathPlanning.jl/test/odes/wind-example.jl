using WindPathPlanning
using OrdinaryDiffEq

using GLMakie, CairoMakie
GLMakie.activate!()
savefig = false

using Random
Random.seed!(1235)

# Path parameters
N = 10
r_max = 5.0
r = rand(-r_max:0.1:r_max, N)
Δs = rand(1:0.1:2, N)

# insert straight line portion
ix = Int(floor(N / 2))
insert!(r, ix, Inf)
insert!(Δs, ix, 3)

s = cumsum(Δs)
Δθ = Δs ./ r

p0 = Point2f(1.0, 1.0)
θ0 = -π / 4
θ = vcat(θ0, θ0 .+ cumsum(Δθ))

r_term = 1.0

# Scenario parameters
v̄ = 1.0     # vehicle airspeed
w̄ = 0.525   # wind speed
θw = π / 2  # wind direction (rel. to positive x-axis)

curve = generate_curve(r, Δs, p0, θ0; r_term)
speed = generate_speed(r, Δs, p0, θ0, v̄, w̄, θw; r_term)

# Define the path dynamics
function s_dynamics(s, p, t)
    speed.(s)
end

# Pass to solvers
tspan = (0.0, s[end] / v̄ * 1.2)
prob = ODEProblem(s_dynamics, [0.0], tspan)
sol = solve(prob, Tsit5())

# Plot progress
f = plot(sol)
lines!([0.0, v̄ * sol.t[end]], [0.0, v̄ * sol.t[end]]; linestyle=:dash, color=:red)
show_or_save(notebooksdir("img", "example1-progress.svg"), f; save=savefig)

# Plot speed
s = getindex.(sol.u, 1)
ṡ = s_dynamics.(s, nothing, nothing)
f2 = lines(sol.t, ṡ)
hlines!([v̄]; color=:red, linestyle=:dash)
show_or_save(notebooksdir("img", "example1-speed.svg"), f2; save=savefig)

# Plot path at regular time intervals
f3 = plot_piecewise_circular_curve(r, Δs, p0, θ0)
Δt = 1
t = 0:Δt:sol.t[end]
s = getindex.(sol.(t), 1)
p = curve.(s)
pts = scatter!(p; color=:cyan, markersize=10, alpha=0.7)
jnc = scatter!([0], [0]; color=:black)
arrows2d!(f3.current_axis.x, [0], [0], [w̄ * cos(θw)], [w̄ * sin(θw)]; color=:blue, shaftwidth=4)

# annotations
padding = 5
text!(0, 0; text="wind", align=(:center, :top), offset=(0, -padding))
text!(p0...; text="start", align=(:center, :bottom), offset=(0, padding))

# legend
axislegend(f3.current_axis.x, [pts, jnc], ["Δt = $Δt", "junctions"])

show_or_save(notebooksdir("img", "example1-path.svg"), f3; save=savefig)
