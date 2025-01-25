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
    random_variables
    dependency
    name::Symbol  
end

Base.show(io::IO, m::SymbolicMeasure) = print(io, m.name)

function SymbolicMeasure(random_variables; dependency = nothing, all_dependent = false, name)
    if isnothing(dependency)
        dependency = ((random_variables...,), )
    end
    return SymbolicMeasure(random_variables, dependency, name)
end

random_variables(m::SymbolicMeasure) = m.random_variables
dependency_structure(m::SymbolicMeasure) = m.dependency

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


#= function measure(random_variables; dependency=nothing) # default dependency = ((vars...,))
    # todo: sanity checks on the  tuple structure
    if isnothing(dependency)
        dependency = ((random_variables...,), )
    end
    return SymbolicMeasure(random_variables, dependency)
end =#

#function
