using JuMP, Gurobi 

model = Model(Gurobi.Optimizer)


# Note: 1 information constraint: E[z_v] == 50.0 results in N+1 = 2 support points x1 and x2 below: 

# Define variables with bounds
# Support points: 
@variable(model, 160.0 <= x1 <= 3580.0) 
@variable(model, 160.0 <= x2 <= 3580.0)
@variable(model, 0.0 <= w1 <= 1.0) # weight of support point x1
@variable(model, 0.0 <= w2 <= 1.0) # weight of support point x2
#@variable(model, obj_var)

# Define H(x1) and H(x2)
@variable(model, H1)
@constraint(model, H1 == ((x1)/(300*30*((54.5 - 50.0)/5000)^(0.5)))^(3/5))

@variable(model, H2)
@constraint(model, H2 == ((x2)/(300*30*((54.5 - 50.0)/5000)^(0.5)))^(3/5))

# Define the constraints implied by probabilities and expectations on a discrete measure: 
@constraint(model, x1*w1 + x2*w2 == 1320.42) # Mean constraint using discrete measures: 
@constraint(model, w1 + w2 == 1.0) # Weight constraint


# One binary variable per support point for the indicator function: 
@variable(model, o1, Bin) # o1 is 1 if H(z1) >= 3.0. o1 is 0 if H(z1) < 3.0
@variable(model, o2, Bin) # o2 is 1 if H(z2) >= 3.0. o2 is 0 if H(z2) < 3.0

h = 2.0 # Possible a design parameter: 

# Define the indicator constraints: 
#= @constraint(model, o1_on, o1 --> {H1 >= h})
@constraint(model, o2_on, o2 --> {H2 >= h})
 =#
@constraint(model, o1 --> {H1 >= h})
@constraint(model, o2 --> {H2 >= h})

#uMP seems to only support binary => condition for indicator constraints, so do we need to write both sides of this equation
#= @constraint(model, o1_off, !o1 --> {H1 <= h - 1e-6}) # Tiny slack to avoid strict inequality
@constraint(model, o2_off, !o2 --> {H2 <= h - 1e-6})  =#

@constraint(model, !o1 --> {H1 <= h - 1e-6}) # Tiny slack to avoid strict inequality
@constraint(model, !o2 --> {H2 <= h - 1e-6}) 

@objective(model, Min, w1*o1 + w2*o2)

set_attribute(model, "TimeLimit", 100)
set_attribute(model, "Presolve", 0)

print(model)

optimize!(model)
solution_summary(model)
objective_value(model)
@show value(x1)
@show value(x2)
@show value(o1)
@show value(o2)
@show value(y)
@show value(H1)
@show value(H2)
@info "Objective value: $(objective_value(model))"