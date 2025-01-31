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
@kwdef struct OUQSystem <: AbstractOUQSystem
    objective::Num
    admissible_set::AdmissibleSet
end

# Contains the reduced OUQ Problem
abstract type AbstractOUQProblem end
struct OUQProblem <: AbstractOUQProblem
    optimization_model::Union{OptimizationProblem, JuMP.GenericModel{Float64}}
    reduction_data::Dict{Any, Any}
end

abstract type AbstractReductionAlgorithm end
struct WinklerExtremalMeasures <: AbstractReductionAlgorithm end
struct StengerCanonicalMoments <: AbstractReductionAlgorithm end

abstract type AbstractOptimizationLanguage end
struct JuMPModel <: AbstractOptimizationLanguage end
struct OptimizationModel <: AbstractOptimizationLanguage end

function OUQProblem(ouq_sys::OUQSystem, reduction_alg::AbstractReductionAlgorithm, optimization_language::AbstractOptimizationLanguage = JuMPModel())
    OUQProblem(ouq_sys, reduction_alg, optimization_language)
end

# QN: 1) Should we create a struct for reduction_data? 
# TODO: 2) create_constraints_map and create_discrete_measure_map may need to dispatch on the reduction_alg
function OUQProblem(ouq_sys::OUQSystem, reduction_alg::WinklerExtremalMeasures, optimization_language::JuMPModel)
    constraints_map = create_constraints_map(ouq_sys.admissible_set) # 
    discrete_measure_map = create_discrete_measure_map(ouq_sys.admissible_set)
    reduction_data = Dict(:constraints_map => constraints_map, :discrete_measure_map => discrete_measure_map)
    optimization_model = JuMP.Model()
    OUQProblem(optimization_model, reduction_data)
end


