
struct SymbolicMeasure 
    random_variables::Vector{Num}
    independent_random_variables::Dict{Symbol, Union{Num, Vector{Num}}} # Num for a single independent random variable. Vector{Num} for dependent random variables grouped together. Transformations dispatch on Num vs Vector{Num}.
    name::Symbol  
end

Base.show(io::IO, m::SymbolicMeasure) = print(io, m.name)

"""
    `SymbolicMeasure(random_variables::Vector{Num}; dependent::Vector{Tuple{Num, Num}} = Tuple{Num, Num}[], all_dependent::Bool = false, name = :__default_sym_measure)`

Builds a symbolic measure induced by the vector of `random_variable`s. 
By default, each of the `random_variables` is independent from the others. This can be modified by: 
    - Setting `all_dependent = true` which makes all the random variables dependent.
    - Setting `dependent` to mark the subset of random variables that are dependent. This subset is independent from the rest of the random variables.

Example: 
- `SymbolicMeasure([x,y,z], dependent = [(x,y)])` specifies that `x` and `y` are dependent on each other and mutually independent of `z`.

Arguments: 
- `random_variables::Vector{Num}`: A vector of random variables.
- `dependent::Vector{Tuple{Num, Num}}`: A vector of tuples of random variables that are dependent on each other.
- `all_dependent::Bool`: Defaults to `false`. If true, all the random variables are dependent.
- `name::Symbol`: Defaults to `:__default_sym_measure`. The name of the symbolic measure.
"""
function SymbolicMeasure(random_variables::Vector{Num}; dependent::Vector{Tuple{Num, Num}} = Tuple{Num, Num}[], all_dependent::Bool = false, name = :__default_sym_measure)
    independent_random_variables = Dict{Symbol, Union{Num, Vector{Num}}}()
    if all_dependent
        ind_var_name = concat_var_names(random_variables)
        independent_random_variables[ind_var_name] = random_variables
    else
        for dep_tuple in dependent
            dep_vars = collect(dep_tuple)
            ind_var_name = concat_var_names(dep_vars)
            independent_random_variables[ind_var_name] = dep_vars
        end
        for rand_var in setdiff(random_variables, values(independent_random_variables))
            ind_var_name = concat_var_names(rand_var)
            independent_random_variables[ind_var_name] = rand_var
        end
    end
    return SymbolicMeasure(random_variables, independent_random_variables, name)
end

function concat_var_names(random_variables::Vector{Num})
    return Symbol("__" * join(String.(nameof.(random_variables))))
end

function concat_var_names(random_variable::Num)
    return Symbol("__" * join(String(nameof(random_variable))))
end

abstract type AbstractAdmissibleSet end
struct AdmissibleSet <: AbstractAdmissibleSet
    symbolic_measure::SymbolicMeasure   
    #constraints::Vector{Union{Equation, Inequality}} QN: Are constraints containing multiple random variables allowed?
    constraints_map::Dict{Num, Vector{Union{Equation, Inequality}}}
    function AdmissibleSet(symbolic_measure, constraints)
        constraints_map = Dict(var => Union{Equation, Inequality}[] for var in symbolic_measure.random_variables)
        for c in constraints
            matches = [var for var in symbolic_measure.random_variables if isequal(only(get_variables(c)), var)] # Only specifies that constraints should be in terms of a single random variable.
            length(matches) == 1 || throw(ArgumentError("Constraint $c can only be formulated in terms of random variables specifed in the `symbolic_measure`"))
            push!(constraints_map[only(matches)], c)
        end
        return new(symbolic_measure, constraints_map)
    end
end

function Base.show(io::IO, a::AdmissibleSet)
    println("Symbolic Measure: ", a.symbolic_measure)
    println("Information Constraints:")
    display(reduce(vcat, (values(a.constraints_map))))
    @debug display(a.constraints_map)
end

abstract type AbstractOUQSystem end
struct OUQSystem <: AbstractOUQSystem
    objective
    admissible_set::AdmissibleSet
end