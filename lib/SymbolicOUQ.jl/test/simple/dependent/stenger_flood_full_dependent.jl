using Symbolics, ModelingToolkit
using SymbolicOUQ

ENV["JULIA_DEBUG"] = "SymbolicOUQ"

@macroexpand1 rand_vars = @random_variables begin
    Independent([Q,Kₛ,Zᵥ,Zₘ],
    bounds = [
        (160.0, 3580.0),
        (12.55, 47.45),
        (49.0, 51.0),
        (54.0, 55.0)
    ])
end

rand_vars = @random_variables begin
    Independent([Q,Kₛ,Zᵥ,Zₘ],
    bounds = [
        (160.0, 3580.0),
        (12.55, 47.45),
        (49.0, 51.0),
        (54.0, 55.0)
    ])
end

_deb_1




dump(:(rand_vars = @random_variables begin
    Independent(Q, bounds = (160.0, 3580.0))
    Independent(Kₛ, bounds = (12.55, 47.45))
    Independent(Zᵥ, bounds = (49.0, 51.0))
    Independent(Zₘ, bounds = (54.0, 55.0))
end))


constraints = [
    𝔼(Q) ~ 1320.42
    𝔼(Kₛ) ~ 30.0
    𝔼(Zᵥ) ~ 50.0
    𝔼(Zₘ) ~ 54.5
#=     𝔼(Q^2) ~ 2.1632e6
    𝔼(Kₛ^2) ~ 949.137
    𝔼(Zᵥ^2) ~ 7501.0/3.0
    𝔼(Zₘ^2) ~ 8911.0/3.0 =#
#=     𝔼(Q^3) ~ 4.18e9
    𝔼(Kₛ^3) ~ 31422.3
    𝔼(Zᵥ^3) ~ 125050.0
    𝔼(Zₘ^3) ~ 647569.0/4.0 =#
]