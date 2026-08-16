"""
    @random_variables begin
        Independent(x, bounds = (lb, ub))
        Independent([y, z], bounds = ((lb_y, ub_y), (lb_z, ub_z)))
    end

Declare the random variables of an OUQ problem. Each top-level `Independent(...)` line denotes a group that is
mutually independent of the other groups; passing a vector inside
`Independent` declares a dependent group. `bounds` are required for every variable

Returns an
`OrderedDict{Symbol, Union{Num, Vector{Num}}}` mapping a *randvargroup key* to the
underlying `Symbolics` variable (or vector of variables, for a dependent
group). The group key has the form `:_x` for an independent scalar variable
and `:_xy…` concatenated from member names for a dependent group.

This same keys are used for the maps placed in the `reduction_data` field of `OUQSystem`.
"""
macro random_variables(block)
    lines = block isa Expr && block.head === :block ? block.args : [block]
    Base.remove_linenums!(block)

    expansions = Expr(:block)

    push!(
        expansions.args,
        :(
            local randvargroups_dict =
                OUQBase.OrderedCollections.OrderedDict{Symbol, Union{Num, Vector{Num}}}()
        ),
    )
    for line in lines
        @assert line isa Expr && line.head === :call && line.args[1] === :Independent "Each line must be of the form `Independent(var_name)`"
        pair = _build_independent_expr(line)
        push!(expansions.args, :(push!(randvargroups_dict, $pair)))
    end
    push!(expansions.args, :(randvargroups_dict))
    return expansions
end

function _build_independent_expr(line::Expr)
    @debug "line: $line"
    # Single variable case:
    var_names = line.args[2]
    if var_names isa Symbol
        @assert length(line.args) == 3 && line.args[3].args[1] == :bounds "Bounds must be specified for each variable"
        var_bound = line.args[3].args[2]
        # Use esc() to evaluate @variables in the caller's scope
        return quote
            var_binding =
                first($(esc(:(Symbolics.@variables $var_names, [bounds = $var_bound]))))
            Symbol(:_, nameof(var_binding)) => var_binding
        end
        # Multiple dependent variables:
    elseif var_names isa Expr && var_names.head == :vect
        var_names_vec = var_names.args
        @assert length(line.args) == 3 && line.args[3].args[1] == :bounds "Bounds must be specified for each variable"
        pushes_exprs = Expr[]
        # Note that this creates an Expr at parse time to push to a variable var_group defined at runtime:
        for (i, var_name) in enumerate(var_names_vec)
            var_bounds = line.args[3].args[2].args[i]
            push!(
                pushes_exprs,
                :(
                    push!(
                        var_group,
                        first(
                            $(esc(:(Symbolics.@variables $var_name, [bounds = $var_bounds]))),
                        ),
                    )
                ),
            )
        end
        return quote
            var_group = Num[]
            $(Expr(:block, pushes_exprs...))
            Symbol(:_, $(var_names_vec)...) => var_group
        end
    end
end

abstract type AbstractReductionAlgorithm end

"""
    WinklerExtremalMeasures()

Reduction algorithm selector that reduces the search over an
infinite-dimensional moment space to a finite number of support points and
weights, leveraging Winkler's theorem on extremal measures.

Reference: Gerhard Winkler, "Extreme Points of Moment Sets", Mathematics of
Operations Research, 13(4), 1988.
"""
struct WinklerExtremalMeasures <: AbstractReductionAlgorithm end

"""
    StengerCanonicalMoments(; support_alg = EigvalSupportAlg(),
                              weight_alg  = EigvecWeightAlg())

Reduction algorithm selector that parameterises each group's measure by
canonical moments. The `support_alg` and `weight_alg` arguments control how
support points and weights are recovered from the canonical-moment
parameterisation.

Reference: J. Stenger, F. Gamboa, M. Keller, and B. Iooss, "Canonical Moments
for Optimal Uncertainty Quantification on a Variety", International Conference
on Geometric Science of Information, pp. 571-578, 2019.
"""
struct StengerCanonicalMoments{
        SA <: CanonicalMoments.AbstractSupportAlg,
        WA <: CanonicalMoments.AbstractWeightAlg,
    } <: AbstractReductionAlgorithm
    support_alg::SA
    weight_alg::WA
    function StengerCanonicalMoments(;
            support_alg = EigvalSupportAlg(),
            weight_alg = EigvecWeightAlg(),
        )
        return new{typeof(support_alg), typeof(weight_alg)}(support_alg, weight_alg)
    end
end

abstract type AbstractReductionData end

"""
    WinklerReductionData

Internal struct to store data needed for the Winkler transformation.

$(TYPEDFIELDS)
"""
struct WinklerReductionData <: AbstractReductionData
    "Information constraints assigned to each random-variable group."
    constraints_map::OrderedDict{Symbol, Vector{Union{Equation, Inequality}}}
    "Symbolic discrete measure assigned to each random-variable group."
    discrete_measure_map::OrderedDict{Symbol, DiscreteMeasure}
    "Decision variables assigned to each random-variable group."
    decision_vars_map::OrderedDict{Symbol, Vector{Num}}
    "Decision variables introduced by the support points and weights."
    decision_vars::Vector{Num}
end

function WinklerReductionData(
        constraints,
        random_variable_map,
        reduction_alg::WinklerExtremalMeasures,
    )
    constraints_map = create_constraints_map(random_variable_map, constraints)
    discrete_measure_map, decision_vars_map = create_discrete_measure_map(random_variable_map, constraints_map, reduction_alg)
    decision_vars = reduce(vcat, values(decision_vars_map); init = Num[])
    return WinklerReductionData(constraints_map, discrete_measure_map, decision_vars_map, decision_vars)
end

"""
    StengerReductionData

Internal struct to store data needed for the Stenger canonical-moment
transformation.

$(TYPEDFIELDS)
"""
struct StengerReductionData{
        SA <: CanonicalMoments.AbstractSupportAlg,
        WA <: CanonicalMoments.AbstractWeightAlg,
    } <: AbstractReductionData
    "Information constraints assigned to each random-variable group."
    constraints_map::OrderedDict{Symbol, Vector{Union{Equation, Inequality}}}
    "Symbolic discrete measure recovered from each group's canonical moments."
    discrete_measure_map::OrderedDict{Symbol, DiscreteMeasure}
    "Decision variables assigned to each random-variable group."
    decision_vars_map::OrderedDict{Symbol, Vector{Num}}
    "Decision variables introduced by the free canonical moments."
    decision_vars::Vector{Num}
    "Algorithm used to recover support points from canonical moments."
    support_alg::SA
    "Algorithm used to recover weights from canonical moments."
    weight_alg::WA
end

function StengerReductionData(
        constraints,
        random_variable_map,
        reduction_alg::StengerCanonicalMoments,
    )
    constraints_map = create_constraints_map(random_variable_map, constraints)
    discrete_measure_map, decision_vars_map = create_discrete_measure_map(random_variable_map, constraints_map, reduction_alg)
    decision_vars = reduce(vcat, values(decision_vars_map); init = Num[])
    return StengerReductionData(
        constraints_map,
        discrete_measure_map,
        decision_vars_map,
        decision_vars,
        reduction_alg.support_alg,
        reduction_alg.weight_alg,
    )
end

create_reduction_data(constraints, random_variable_map, reduction_alg::WinklerExtremalMeasures) =
    WinklerReductionData(constraints, random_variable_map, reduction_alg)

create_reduction_data(constraints, random_variable_map, reduction_alg::StengerCanonicalMoments) =
    StengerReductionData(constraints, random_variable_map, reduction_alg)

abstract type ObjectiveType end
struct ExpectationObjective <: ObjectiveType
    _obj::Union{Num, BasicSymbolic}
end
struct ProbabilityObjective <: ObjectiveType
    _obj::Union{Num, BasicSymbolic}
end

# Walk to leaves of expression. If we see a ℙ_ operator, mark the objective as a probability objective; if we see a 𝔼_ operator, mark it as an expectation objective.
function process_objective(objective::Union{Num, SymbolicUtils.BasicSymbolic})
    is_probability = Ref(false)
    is_expectation = Ref(false)
    objective_expression = objective isa Num ? value(objective) : objective

    objective_classifier = SymbolicUtils.Postwalk(
        ex -> begin
            if SymbolicUtils.iscall(ex)
                op = SymbolicUtils.operation(ex)
                if op isa ℙ_
                    is_probability[] = true
                elseif op isa 𝔼_
                    is_expectation[] = true
                end
            end
            return nothing
        end;
        filter = ouq_substitute_filter,
    )
    objective_classifier(objective_expression)

    if is_probability[] && !is_expectation[]
        return ProbabilityObjective(objective)
    elseif is_expectation[] && !is_probability[]
        return ExpectationObjective(objective)
    elseif is_probability[] && is_expectation[]
        throw(ArgumentError("Objective cannot mix 𝔼 and ℙ operators."))
    else
        throw(ArgumentError("Objective must contain at least one 𝔼 or ℙ operator."))
    end
end

abstract type AbstractOUQSystem end

"""
$(TYPEDEF)

The symbolic OUQ specification.

$(TYPEDFIELDS)
"""
struct OUQSystem{O, M, C, V, R, P} <: AbstractOUQSystem
    "OUQ objective."
    objective::O
    "Function relating objective to random variables. `nothing` if Symbolic expression provided in `objective`, `ODESystem` or `ODEProblem` are accepted"
    model::M
    "Information constraints."
    constraints::C
    "Map of the `randvargroup` to the corresponding `Symbolics` random variables."
    random_variable_map::V
    "Populated reduction data. Internal maps whose keys are `randvargroup`s"
    reduction_data::R
    "Parameters of the OUQ problem"
    parameters::P
end

function OUQSystem(;
        objective,
        model = nothing,
        constraints,
        random_variable_map,
        reduction_alg::AbstractReductionAlgorithm,
        parameters = SciMLBase.NullParameters(),
    )
    objective = process_objective(objective)
    reduction_data = create_reduction_data(constraints, random_variable_map, reduction_alg)
    return OUQSystem(
        objective,
        model,
        constraints,
        random_variable_map,
        reduction_data,
        parameters,
    )
end


# Contains the reduced OUQ Problem
abstract type AbstractOUQProblem end

"""
    OUQProblem(ouq_sys::OUQSystem, language; parammap = NullParameters(), kwargs...)

The numeric optimisation problem produced from an [`OUQSystem`](@ref). The
constructor calls the internal `construct_optimization_problem` pipeline and
stores the resulting model in `optim_model`, plus any intermediate artifacts
in `debug_info`.

# Arguments
- `language::AbstractOptimizationLanguage` — either [`JuMPLang`](@ref) or
  [`OptimizationLang`](@ref). `OptimizationLang` carries its formulation as a
  type parameter: use `OptimizationLang(Oracle())` for callable oracle
  construction and `OptimizationLang(Symbolic())` for symbolic
  `OptimizationProblem` construction.
- `parammap` — values for any parameters appearing in the objective or
  constraints.

# Fields
- `optim_model::Union{OptimizationProblem, JuMP.GenericModel{Float64}}`
- `debug_info::NamedTuple`
"""
struct OUQProblem <: AbstractOUQProblem
    optim_model::Union{OptimizationProblem, JuMP.GenericModel{Float64}}
    debug_info::NamedTuple
end

abstract type AbstractOptimizationLanguage end

"""
    Oracle()

Marker selecting callable-oracle construction for [`OptimizationLang`](@ref).

# Usage

```julia
OUQProblem(ouq_sys, OptimizationLang(Oracle()))
```

The resulting optimization problem evaluates its objective and constraints
through compiled callable functions.
"""
struct Oracle end

"""
    Symbolic()

Marker selecting symbolic-system construction for [`OptimizationLang`](@ref).

# Usage

```julia
OUQProblem(ouq_sys, OptimizationLang(Symbolic()))
```

The resulting optimization problem is built from a ModelingToolkit
`OptimizationSystem` and retains its symbolic structure.
"""
struct Symbolic end

"""
    OptimizationLang(formulation::Union{Oracle,Symbolic}) <: AbstractOptimizationLanguage

Backend marker selecting `Optimization.OptimizationProblem` as the compilation
target for [`OUQProblem`](@ref). The formulation is explicit:
use `OptimizationLang(Oracle())` for callable oracle construction and
`OptimizationLang(Symbolic())` for symbolic `OptimizationProblem` construction.
"""
struct OptimizationLang{F <: Union{Oracle, Symbolic}} <: AbstractOptimizationLanguage end

OptimizationLang(::F) where {F <: Union{Oracle, Symbolic}} = OptimizationLang{F}()

"""
    JuMPLang <: AbstractOptimizationLanguage

Backend marker selecting `JuMP.Model` as the compilation target for
[`OUQProblem`](@ref). JuMP construction is algebraic/symbolic, so it does not
carry an Oracle/Symbolic formulation marker.
"""
struct JuMPLang <: AbstractOptimizationLanguage end

function OUQProblem(
        ouq_sys::OUQSystem,
        optimization_language::AbstractOptimizationLanguage;
        parammap = SciMLBase.NullParameters(),
        kwargs...,
    )
    optim_model, debug_info = construct_optimization_problem(
        ouq_sys,
        parammap,
        optimization_language;
        kwargs...,
    )
    return OUQProblem(optim_model, debug_info)
end
