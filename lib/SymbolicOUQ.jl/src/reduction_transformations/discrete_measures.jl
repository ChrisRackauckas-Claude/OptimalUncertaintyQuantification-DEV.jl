using DiscreteMeasures

using SymbolicOUQ
exportall(SymbolicOUQ)

#= function DiscreteMeasures.ProductDiscreteMeasure(admissible_set::AbstractAdmissibleSet)
end =#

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


