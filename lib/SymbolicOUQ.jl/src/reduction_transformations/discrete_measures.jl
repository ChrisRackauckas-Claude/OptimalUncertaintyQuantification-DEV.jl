using DiscreteMeasures

using SymbolicOUQ
exportall(SymbolicOUQ)
ENV["JULIA_DEBUG"] = "all"

using OrderedCollections
#= function DiscreteMeasures.ProductDiscreteMeasure(admissible_set::AbstractAdmissibleSet)
end =#

# Creates a 1D DiscreteMeasure (dispatches on Num vs Vector{Num}) with `n_supports` supports. The supports `x` and weights `w` are vectors of symbolic variables.
function create_discrete_measure(ind_var_name::Symbol, random_variable::Num, n_supports::Int64)
    support_name = Symbol(ind_var_name, :_x)
    weight_name = Symbol(ind_var_name, :_w)

    decision_vars = Symbolics.@variables  begin
        $support_name[1:n_supports], [bounds = getbounds(random_variable)]
        $weight_name[1:n_supports], [bounds = (0.0, 1.0)]
    end
    decision_vars = Symbolics.scalarize(decision_vars)    
    return DiscreteMeasure(decision_vars[1], decision_vars[2])
end

function create_discrete_measure(random_variables::Vector{Num}, n_supports)
    @error "Not implemented for dependent random variables"
end

# Each constraint is assigned to the independent random variable it is part of.
# Currently, each constraint can only be defined in terms of a single random variable.
function create_constraints_map(admissible_set::AbstractAdmissibleSet)
    constraints_map = OrderedDict(var => Union{Equation, Inequality}[] for var in keys(admissible_set.random_variable_map))
    for c in admissible_set.constraints
        matches = [k for (k,v) in admissible_set.random_variable_map if isequal(only(get_variables(c)), v)] # Only specifies that constraints should be in terms of a single random variable.
        length(matches) == 1 || throw(ArgumentError("Constraint $c can only be formulated in terms of random variables specifed in the `symbolic_measure`"))
        push!(constraints_map[only(matches)], c)
    end
    return constraints_map
end

constraints_map = create_constraints_map(admissible_set)



function create_discrete_measure_map(admissible_set::AbstractAdmissibleSet)
end

dm_map = OrderedDict{Symbol, DiscreteMeasure}()
for (k, v) in constraints_map
    n_supports = length(v) + 1
    @debug "Creating discrete measure for $k with $n_supports supports"
    dm_map[k] = create_discrete_measure(k, admissible_set.random_variable_map[k], n_supports)
end




function create_product_discrete_measure(admissible_set::AbstractAdmissibleSet)
    dm_map = Dict{Symbol, DiscreteMeasure}()
    for (k, v) in admissible_set.symbolic_measure.independent_random_variables
        n_supports = length(admissible_set.constraints_map[v]) + 1 # TODO: Dependent variable case
        dm_map[k] = create_discrete_measure(v, n_supports)
    end
    @show dm_map
    return dm_map, ProductDiscreteMeasure(collect(values(dm_map))) # Don't need dm_map but helps with debugging
end




dm_map, pdm = create_product_discrete_measure(admissible_set)

dm = DiscreteMeasure(decision_vars2[1], decision_vars2[2])

f(x) = x

expectation(f, pdm)

expectation(f, dm_map[:__a])

discrete_measure_map = Vector[]

num_dependent_vars = length(admissible_set.symbolic_measure.independent_random_variables[:__abcd])

constraints = admissible_set.constraints_map[:__abcd]

x = Vector{Vector{Num}}(undef, N +1)
for i in 1:N+1
    x[i] = [@variables ($x_name)[i, j] for j in 1:num_dependent_vars]
end

x = :__abcd
N = length(constraints)
x_name = (Symbol(x, :__x1))

# Multi-dimensional case: 
x = Vector{Vector{Num}}

@variables ($x_name)[1:N+1, 1:num_dependent_vars]


@variables 
for (k, v) in admissible_set.constraints_map
    println(k)
    println(v)
    @show length(v)
end



dependency = dependency_structure(admissible_set.symbolic_measure)
length(dependency)
#dep_tuple_name = Symbol(String(join("__", nameof.()))

Symbol("__" * join(String.(nameof.(random_variables))))


