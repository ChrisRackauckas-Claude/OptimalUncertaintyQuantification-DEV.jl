using OrdinaryDiffEq
prob_de = ODEProblem(jet_engine!, [1.0, 1.0], (0.0, 5.0))
sol_demin = solve(prob_de, Tsit5())

plot(sol_demin; vars = (2))