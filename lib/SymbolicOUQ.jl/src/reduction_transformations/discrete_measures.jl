using DiscreteMeasures

using SymbolicOUQ
exportall(SymbolicOUQ)


#= function DiscreteMeasures.ProductDiscreteMeasure(admissible_set::AbstractAdmissibleSet)
end =#

# Creates a 1D DiscreteMeasure (dispatches on Num vs Vector{Num}) with `n_supports` supports. The supports `x` and weights `w` are vectors of symbolic variables.
function create_discrete_measure(random_variable::Num, n_supports::Int64)
    support_name = Symbol(:__, nameof(random_variable), :__x)
    weight_name = Symbol(:__, nameof(random_variable), :__w)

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


