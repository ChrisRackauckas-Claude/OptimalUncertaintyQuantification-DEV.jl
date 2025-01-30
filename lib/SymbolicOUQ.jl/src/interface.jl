using OrderedCollections
using Symbolics
using DiscreteMeasures
using Optimization, JuMP

macro random_variables(block)
    lines = block isa Expr && block.head === :block ? block.args : [block]
    Base.remove_linenums!(block)

    expansions = Expr(:block)

    push!(expansions.args, :(local ind_vars_dict = SymbolicOUQ.OrderedCollections.OrderedDict{Symbol,Union{Num,Vector{Num}}}()))
    for line in lines
        @assert line isa Expr && line.head === :call && line.args[1] === :Independent "Each line must be of the form `Independent(var_name)`"
        pair = _build_independent_expr(line)
        push!(expansions.args, :(push!(ind_vars_dict, $pair)))
    end
    push!(expansions.args, :(ind_vars_dict))
    return expansions
end

function _build_independent_expr(line::Expr)
    var_name = line.args[2]
    if var_name isa Symbol
        # Use esc() to evaluate @variables in the caller's scope
        return quote
            var_binding = first($(esc(:(Symbolics.@variables $var_name))))
            Symbol(:_, nameof(var_binding)) => var_binding
        end
    end
end

abstract type AbstractAdmissibleSet end
struct AdmissibleSet <: AbstractAdmissibleSet
    random_variable_map::OrderedDict{Symbol,Union{Num,Vector{Num}}}
    constraints::Vector{Union{Equation, Inequality}}# A: Yes, all constraints are accepted here. QN: Are constraints containing multiple random variables allowed?
end

function Base.show(io::IO, a::AdmissibleSet)
    println("Random Variables: ", values(a.random_variable_map))
    println("Information Constraints:")
    display(a.constraints)
end

abstract type AbstractOUQSystem end
struct OUQSystem <: AbstractOUQSystem
    objective::Num
    admissible_set::AdmissibleSet
end

# Contains the reduced OUQ Problem
abstract type AbstractOUQProblem end
struct OUQProblem <: AbstractOUQProblem
    optimization_problem::Union{OptimizationProblem, JuMP.GenericModel{Float64}}
end

abstract type AbstractReductionAlgorithm end
struct WinklerExtremalMeasures <: AbstractReductionAlgorithm end
struct StengerCanonicalMoments <: AbstractReductionAlgorithm end

function OUQProblem(ouq_sys::OUQSystem, reduction_alg::AbstractReductionAlgorithm)
    optimization_problem = JuMP.Model()
    return OUQProblem(optimization_problem)
end

# Where to store these for the user to inspect? 
#discrete_measure_map::OrderedDict{Symbol, DiscreteMeasure}
#constraints_map::OrderedDict{Symbol, Vector{Union{Equation, Inequality}}}



