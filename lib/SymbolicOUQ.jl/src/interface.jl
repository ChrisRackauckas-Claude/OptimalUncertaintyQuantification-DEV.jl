"""
The `SymbolicMeasure` function builds a SymbolicMeasure based on the given `random_variable`s and the `dependency` structure.
`random_variables` is pretty simple - just a list of symbolic variables - but `dependency` is a little bit more complicated.
Variables are marked as depending on one another if they are in the same tuple in `dependency`. Suppose we have 
variables `x`, `y`, and `z`, and we know that `x`/`z` and `y` are mutually independent but that `x` and `z` depend 
on one another. We would build a measure with this information by calling `measure([x,y,z], dependency=((x,y),(z,))`.
If no `dependency` is given then we assume that all variables are dependent (e.g. `dependency=((x,y,z))` in the example).
Formally, two variables `a` and `b` depend on one another iff `(…,a,…,b,…) ∈ dependency` or `(…,b,…,a,…) ∈ dependency`.

Variables are considered to be random variables iff they appear in μ.
"""
struct SymbolicMeasure 
    random_variables::Vector{Num}
    independent_random_variables::Dict{Symbol, Vector{Num}}
    name::Symbol  
end

Base.show(io::IO, m::SymbolicMeasure) = print(io, m.name)

function SymbolicMeasure(random_variables::Vector{Num}; dependent::Vector{Tuple{Num, Num}} = Tuple{Num, Num}[], all_dependent::Bool = false, name = :__default_sym_measure)
    independent_random_variables = Dict{Symbol, Vector{Num}}()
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
            ind_var_name = concat_var_names(collect(rand_var))
            independent_random_variables[ind_var_name] = collect(rand_var)
        end
    end
    return SymbolicMeasure(random_variables, independent_random_variables, name)
end

function concat_var_names(random_variables::Vector{Num})
    return Symbol("__" * join(String.(nameof.(random_variables))))
end

#= random_variables(m::SymbolicMeasure) = m.random_variables
dependency_structure(m::SymbolicMeasure) = m.dependency =#

abstract type AbstractAdmissibleSet end
struct AdmissibleSet <: AbstractAdmissibleSet
    symbolic_measure::SymbolicMeasure   
    constraints::Vector{Union{Equation, Inequality}}
end

function Base.show(io::IO, a::AdmissibleSet)
    println("Symbolic Measure: ", a.symbolic_measure)
    println("Information Constraints:")
    display(a.constraints)
end

struct OUQSystem 
    objective
    admissible_set
end


#= function measure(random_variables; dependency=nothing) # default dependency = ((variables...,))
    # todo: sanity checks on the  tuple structure
    if isnothing(dependency)
        dependency = ((random_variables...,), )
    end
    return SymbolicMeasure(random_variables, dependency)
end =#

#function
