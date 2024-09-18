using ForwardDiff
G_low_xt(xt; sol = sol) = Kg(sol, xt[3]).pol(xt[1:2]) + low(Kg(sol, xt[1:2]).rem) # Vector{Float64} to Float64, IntervalBox to Interval

xt = [0.5, 0.5, 4.0]
G_low_xt([0.5, 0.5, 4.0])

t = 0.5
@which evaluate(sol(t), interval(t))

ForwardDiff.gradient([x,t] -> G_low(x, t), [0.5, 0.5, 4.0])

Kg_t(t) = low(evaluate(S(t), t)[2]([1.0, 1.0]))

T_range = LinRange(0.0, 5.0, 100)
Kg_t.(T_range)
#Kg_t_correct_grad(t) = 

Kg_t_grad(t) = backward_fdm(10, 1)(Kg_t, t)
function Kg_t_grad_hand(t)
    dz = zeros(3)
    time_state_grad(dz, [t, 1.0, 1.0], S)
    dz[1]
end

plot(T_range, Kg_t.(T_range), label = "f")

plot!(T_range, Kg_t_grad.(T_range), label = "backward grad")
plot!(T_range, Kg_t_grad_hand.(T_range), label = "grad")



Kg_t([4.0])

ForwardDiff.gradient(Kg_t, [4.0])

using Zygote
Zygote.gradient(Kg_t, [4.0])

using Enzyme
# Enzyme requires both input and output vectors: 
function Kg_t_y!(t::Array{Float64}, y::Array{Float64})
    y[1] = low(evaluate(sol(t[1]), t[1])[2]([0.5, 0.5]))
end

t = [4.0]
y = [0.0]
bt = [0.0]
by = [1.0]

Kg_t_y!(t, y)

Enzyme.autodiff(Enzyme.Forward, Kg_t_y!, Duplicated(t, bt), Duplicated(y, by))

using FiniteDifferences

central_fdm(5, 1)(Kg_t, 4.0)
