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
    @debug "line: $line"
    # Single variable case: 
    var_names = line.args[2]
    if var_names isa Symbol
        var_bound = (line.args[3].args[2].args[1], line.args[3].args[2].args[2])
        # Use esc() to evaluate @variables in the caller's scope
        return quote
            var_binding = first($(esc(:(Symbolics.@variables $var_names, [bounds = $var_bound]))))
            Symbol(:_, nameof(var_binding)) => var_binding
        end
    # Multiple dependent variables:
    elseif var_names isa Expr 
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
    objective::Union{Num, SymbolicUtils.BasicSymbolic} # Equation or Inequality for probabilistic constraints
    admissible_set::AdmissibleSet
end

abstract type AbstractReductionAlgorithm end
struct WinklerExtremalMeasures <: AbstractReductionAlgorithm end
struct StengerCanonicalMoments <: AbstractReductionAlgorithm end


struct ReductionData{A <: AbstractReductionAlgorithm}
    constraints_map::OrderedDict{Symbol, Vector{Union{Equation, Inequality}}}
    discrete_measure_map::OrderedDict{Symbol, DiscreteMeasure}
end

# Contains the reduced OUQ Problem
abstract type AbstractOUQProblem end
struct OUQProblem{A <: AbstractReductionAlgorithm} <: AbstractOUQProblem
    optim_model::Union{OptimizationProblem, JuMP.GenericModel{Float64}}
    reduction_data::ReductionData{A}
end


function ReductionData(ouq_sys::OUQSystem, ::WinklerExtremalMeasures)
    constraints_map = create_constraints_map(ouq_sys.admissible_set)
    discrete_measure_map = create_discrete_measure_map(ouq_sys.admissible_set)
    ReductionData{WinklerExtremalMeasures}(constraints_map, discrete_measure_map)
end

abstract type AbstractOptimizationLanguage end
struct JuMPModel <: AbstractOptimizationLanguage end
struct OptimizationModel <: AbstractOptimizationLanguage end

function OUQProblem(ouq_sys::OUQSystem, reduction_alg::AbstractReductionAlgorithm, optimization_language::AbstractOptimizationLanguage = JuMPModel())
    OUQProblem(ouq_sys, reduction_alg, optimization_language)
end

# TODO: Create_constraints_map and create_discrete_measure_map may need to dispatch on the reduction_alg
function OUQProblem(ouq_sys::OUQSystem, reduction_alg::WinklerExtremalMeasures, optimization_language::JuMPModel)
    reduction_data = ReductionData(ouq_sys, reduction_alg)
    optim_model = construct_optimization_problem(ouq_sys, reduction_data, optimization_language)
    OUQProblem(optim_model, reduction_data)
end


