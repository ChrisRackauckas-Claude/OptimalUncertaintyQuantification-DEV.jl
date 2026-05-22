function instantiate_discrete_measure_map_by_substitution(discrete_measure_map, candidate_map)
    return OrderedDict(
        randvargroup => DiscreteMeasure(
            substitute_candidate_values(support(discrete_measure), candidate_map),
            substitute_candidate_values(weights(discrete_measure), candidate_map),
        )
        for (randvargroup, discrete_measure) in discrete_measure_map
    )
end

function substitute_candidate_values(x, candidate_map)
    return SymbolicUtils.unwrap_const(
        substitute(
            x,
            candidate_map;
            fold = Val(true),
            filterer = ouq_substitute_filter,
        ),
    )
end

function substitute_candidate_values(xs::AbstractVector, candidate_map)
    return [substitute_candidate_values(x, candidate_map) for x in xs]
end

function numeric_oracle_value(value)
    unwrapped_value = SymbolicUtils.unwrap_const(value)
    unwrapped_value isa Number && return unwrapped_value
    return SymbolicUtils.unwrap_const(Symbolics.evaluate(unwrapped_value, Dict()))
end

function build_generated_discrete_measure_builders(discrete_measure_map, decision_vars_map)
    return OrderedDict(
        randvargroup => begin
            vars = decision_vars_map[randvargroup]
            support_f = Symbolics.build_function(
                support(discrete_measure),
                vars;
                expression = Val(false),
            )[1]
            weights_f = Symbolics.build_function(
                weights(discrete_measure),
                vars;
                expression = Val(false),
            )[1]
            candidate -> DiscreteMeasure(support_f(candidate), weights_f(candidate))
        end
        for (randvargroup, discrete_measure) in discrete_measure_map
    )
end

function construct_optimization_problem(
    ouq_sys,
    reduction_data::StengerReductionData,
    parammap,
    ::OptimizationLang{Oracle},
    ::Nothing;
    adtype::AbstractADType = SciMLBase.NoAD(),
    oracle_formulation = :partitioned,
    kwargs...,
)
    decision_vars = reduction_data.decision_vars
    discrete_measure_map = reduction_data.discrete_measure_map
    objective = ouq_sys.objective
    parameter_defaults =
        isa(ouq_sys.parameters, SciMLBase.NullParameters) ? Dict() :
        Dict(parameter => ModelingToolkit.getdefault(parameter) for parameter in ouq_sys.parameters)
    parameter_map = merge(parameter_defaults, anydict(parammap))

    if objective isa ProbabilityObjective
        probability_obj = Symbolics.value(objective._obj)
        if !(SymbolicUtils.iscall(probability_obj) &&
             SymbolicUtils.operation(probability_obj) isa ℙ_)
            error("Expected a top-level probability objective of the form ℙ(condition).")
        end
        objective_argument = SymbolicUtils.unwrap_const(only(SymbolicUtils.arguments(probability_obj)))
        objective_argument = substitute(
            objective_argument,
            parameter_map;
            filterer = ouq_substitute_filter,
        )
        objective_is_probability = true
    elseif objective isa ExpectationObjective
        objective_expression = substitute(
            objective._obj,
            parameter_map;
            filterer = ouq_substitute_filter,
        )
        expectation_obj = Symbolics.value(objective_expression)
        if !(SymbolicUtils.iscall(expectation_obj) &&
             SymbolicUtils.operation(expectation_obj) isa 𝔼_)
            error("Expected a top-level expectation objective of the form 𝔼(f).")
        end
        objective_argument = SymbolicUtils.unwrap_const(only(SymbolicUtils.arguments(expectation_obj)))
        objective_is_probability = false
    else
        error("Objective is not a ProbabilityObjective or ExpectationObjective")
    end

    randvargroups, constituent_random_variables, expression_domain_measure =
        process_expression(objective_argument, ouq_sys; ensure_singleton = false)

    integrand = if objective_is_probability
        support_point -> Symbolics.evaluate(
            substitute(
                objective_argument,
                Dict(constituent_random_variables .=> support_point);
                filterer = ouq_substitute_filter,
            ),
            Dict(),
        )
    else
        support_point -> SymbolicUtils.unwrap_const(
            substitute(
                objective_argument,
                Dict(constituent_random_variables .=> support_point);
                fold = Val(true),
                filterer = ouq_substitute_filter,
            ),
        )
    end

    decision_var_bounds = ModelingToolkit.getbounds.(decision_vars)
    lb = first.(decision_var_bounds)
    ub = last.(decision_var_bounds)
    u0 = 0.5 .* (lb .+ ub)

    objective_f = if oracle_formulation == :substitution
        substitution_objective_f = function(candidate, ps)
            candidate_map = Dict(decision_vars .=> candidate)
            numeric_discrete_measure_map = instantiate_discrete_measure_map_by_substitution(
                discrete_measure_map,
                candidate_map,
            )
            expression_domain_measure =
                length(randvargroups) == 1 ?
                numeric_discrete_measure_map[only(randvargroups)] :
                ProductDiscreteMeasure([
                    numeric_discrete_measure_map[randvargroup]
                    for randvargroup in randvargroups
                ])
            return numeric_oracle_value(expectation(integrand, expression_domain_measure))
        end
        debug_info = Dict{Symbol,Any}(
            :objective_f => substitution_objective_f,
            :decision_vars_cand => u0,
            :parammap => parameter_map,
            :objective_argument => objective_argument,
            :randvargroups => randvargroups,
            :constituent_random_variables => constituent_random_variables,
            :expression_domain_measure => expression_domain_measure,
            :oracle_formulation => oracle_formulation,
        )
        substitution_objective_f
    elseif oracle_formulation == :generated
        decision_vars_map = reduction_data.decision_vars_map
        group_names = collect(keys(decision_vars_map))
        group_num_decision_vars = length.(values(decision_vars_map))
        group_ends = cumsum(group_num_decision_vars)
        group_starts = [1; group_ends[1:end-1] .+ 1]
        group_ranges = UnitRange.(group_starts, group_ends)
        group_indices = [only(findall(==(randvargroup), group_names)) for randvargroup in randvargroups]
        generated_measure_builders =
            build_generated_discrete_measure_builders(discrete_measure_map, decision_vars_map)
        generated_builders_vec = [generated_measure_builders[group_name] for group_name in group_names]

        generated_objective_f = function(candidate, ps)
            discrete_measures = [
                generated_builders_vec[i](view(candidate, group_ranges[i]))
                for i in eachindex(generated_builders_vec)
            ]
            expression_domain_measure =
                length(group_indices) == 1 ?
                discrete_measures[only(group_indices)] :
                ProductDiscreteMeasure(discrete_measures[group_indices])
            return numeric_oracle_value(expectation(integrand, expression_domain_measure))
        end
        debug_info = Dict{Symbol,Any}(
            :objective_f => generated_objective_f,
            :decision_vars_cand => u0,
            :parammap => parameter_map,
            :objective_argument => objective_argument,
            :randvargroups => randvargroups,
            :constituent_random_variables => constituent_random_variables,
            :expression_domain_measure => expression_domain_measure,
            :oracle_formulation => oracle_formulation,
            :group_ranges => group_ranges,
        )
        generated_objective_f
    elseif oracle_formulation == :partitioned
        decision_vars_map = reduction_data.decision_vars_map
        group_names = collect(keys(decision_vars_map))
        group_num_decision_vars = length.(values(decision_vars_map))
        group_ends = cumsum(group_num_decision_vars)
        group_starts = [1; group_ends[1:end-1] .+ 1]
        group_ranges = UnitRange.(group_starts, group_ends)
        group_indices = [only(findall(==(randvargroup), group_names)) for randvargroup in randvargroups]
        same_group_size = all(==(first(group_num_decision_vars)), group_num_decision_vars)
        transform_functors = [
            DiscreteMeasureTransform1(get_raw_moment_sequence(
                reduction_data.constraints_map[randvargroup],
                only(ouq_sys.random_variable_map[randvargroup]),
            ))
            for randvargroup in group_names
        ]
        support_alg = reduction_data.support_alg
        weight_alg = reduction_data.weight_alg

        partitioned_objective_f = function(candidate, ps)
            discrete_measures = if same_group_size
                candidate_matrix = reshape(candidate, first(group_num_decision_vars), length(group_names))
                [
                    transform_functors[i](
                        view(candidate_matrix, :, i);
                        support_alg,
                        weight_alg,
                    )
                    for i in eachindex(transform_functors)
                ]
            else
                [
                    transform_functors[i](
                        view(candidate, group_ranges[i]);
                        support_alg,
                        weight_alg,
                    )
                    for i in eachindex(transform_functors)
                ]
            end
            expression_domain_measure =
                length(group_indices) == 1 ?
                discrete_measures[only(group_indices)] :
                ProductDiscreteMeasure(discrete_measures[group_indices])
            return numeric_oracle_value(expectation(integrand, expression_domain_measure))
        end
        debug_info = Dict{Symbol,Any}(
            :objective_f => partitioned_objective_f,
            :decision_vars_cand => u0,
            :parammap => parameter_map,
            :objective_argument => objective_argument,
            :randvargroups => randvargroups,
            :constituent_random_variables => constituent_random_variables,
            :expression_domain_measure => expression_domain_measure,
            :oracle_formulation => oracle_formulation,
            :group_ranges => group_ranges,
            :same_group_size => same_group_size,
        )
        partitioned_objective_f
    else
        error("Unknown canonical moments oracle formulation: $(oracle_formulation). Use :partitioned, :substitution, or :generated.")
    end

    opt_f = OptimizationFunction(objective_f, adtype)
    opt_prob = OptimizationProblem(opt_f, u0, parammap; lb, ub, kwargs...)
    return opt_prob, debug_info
end
#= 
## OLD ORACLE: 
function construct_optimization_problem(ouq_sys::OUQSystem{<:Union{ProbabilityObjective,ExpectationObjective},StengerCanonicalMoments}, parammap, ::OptimizationLang{Oracle}; adtype::AbstractADType=SciMLBase.NoAD(), kwargs...)
    _raw_moments_map = raw_moments_map(ouq_sys)
    _p_free_map = p_free_map(ouq_sys)
    _p_frees_vec = reduce(vcat, values(_p_free_map))
    _p_frees_cand = fill(0.5, length(_p_frees_vec))

    support_alg = ouq_sys.reduction_data.support_alg
    weight_alg = ouq_sys.reduction_data.weight_alg


    # Note: The parammap substitution is written for efficiency and does not fully follow the spirit of OptimizationProblem.
    # The idea is by the time we get here, we assume the parammap is already final
    # So I substitute it right away, so OptimizationProblem does not know there are parameters.
    # This is only for the oracle case. 
    # And we only have the oracle case for canonical moments. 

    # Oracle reductions eagerly substitute parameter defaults because the generated
    # objective function takes only optimization candidates and no parameter vector.
    paramsdefs_map =
        isa(ouq_sys.parameters, SciMLBase.NullParameters) ? Dict() :
        Dict(k => ModelingToolkit.getdefault(k) for k in ouq_sys.parameters)
    parammap = merge(paramsdefs_map, anydict(parammap))

    if isa(ouq_sys.objective, ProbabilityObjective)
        probability_obj = ouq_sys.objective._obj
        if !(SymbolicUtils.iscall(probability_obj) &&
             SymbolicUtils.operation(probability_obj) isa ℙ_)
            error("Expected a top-level probability objective of the form ℙ(condition).")
        end
        condition = SymbolicUtils.unwrap_const(only(SymbolicUtils.arguments(probability_obj)))
        condition = substitute(condition, parammap; filterer=ouq_substitute_filter)
        obj_expression = condition # See note above
    elseif isa(ouq_sys.objective, ExpectationObjective)
        obj_expression = substitute(
            ouq_sys.objective._obj,
            parammap;
            filterer=ouq_substitute_filter,
        )
    else
        error("Objective is not a ProbabilityObjective or ExpectationObjective")
    end

    group_names = get_ordered_group_names(obj_expression, ouq_sys; ensure_singleton=false, ensure_all=true)
    constituent_random_variables = reduce(vcat, ouq_sys.admissible_set.random_variable_map[group_name] for group_name in group_names)
    num_groups = length(group_names)
    num_groups == length(keys(_raw_moments_map)) || error("Objective is not composed of every independent random variable group.")

    if num_groups == 1
        expression_domain_measure_func = (discrete_measure_vec) -> discrete_measure_vec[1]
    else
        expression_domain_measure_func = (discrete_measure_vec) -> ProductDiscreteMeasure([discrete_measure_vec[i] for i in 1:num_groups])
    end

    group_num_decision_vars = map(length, values(_p_free_map))
    total_num_decision_vars = sum(group_num_decision_vars)
    if all(x -> x == group_num_decision_vars[1], group_num_decision_vars) # All groups have the same number of constraints and decision variables, formulate a matrix
        partition = (p_frees_cand) -> transpose(reshape(p_frees_cand, group_num_decision_vars[1], length(group_num_decision_vars)))
    else
        #error("This is most likely implemented incorrectly")
        partition = (p_frees_cand) -> begin
            end_idxs = cumsum(group_num_decision_vars)
            start_idxs = [1; end_idxs[1:end-1] .+ 1]
            return [view(p_frees_cand, s:e) for (s, e) in zip(start_idxs, end_idxs)]# else, formulate a vector of vectors
        end # else, formulate a vector of vectors
    end

    transform_functors_vec = map(DiscreteMeasureTransform1, values(_raw_moments_map))

    if isa(ouq_sys.objective, ProbabilityObjective)
        # TODO: Dispatch on Probability Function approximation here.
        ouq_obj_f = (rand_var_vec) -> Symbolics.evaluate(
            substitute(
                condition,
                Dict(constituent_random_variables .=> rand_var_vec);
                filterer=ouq_substitute_filter,
            ),
            Dict(),
        )
    elseif isa(ouq_sys.objective, ExpectationObjective)
        #expectation_rule = @rule 𝔼(~f) => expectation((single_support) -> substitute(~f, Dict(constituent_random_variables .=> single_support)), discrete_measure)
        expectation_obj = Symbolics.value(obj_expression)
        if !(SymbolicUtils.iscall(expectation_obj) &&
             SymbolicUtils.operation(expectation_obj) isa 𝔼_)
            error("Expected a top-level expectation objective of the form 𝔼(f).")
        end
        f = only(SymbolicUtils.arguments(expectation_obj))
        # QN: Will variables always be passed in right order? Should be correct since this order is preserved in getting the expression_domain_measure.
        ouq_obj_f = (rand_var_vec) -> substitute(
            f,
            Dict(constituent_random_variables .=> rand_var_vec);
            filterer=ouq_substitute_filter,
        )
    else
        error("Objective is not a ProbabilityObjective or ExpectationObjective")
    end

    @inline function joint_law_pdm(p_frees_cand) # Separated out for debugging. 
        _partitioned_p_frees = partition(p_frees_cand)
        _discrete_measure_vec = [f(row; support_alg, weight_alg) for (f, row) in zip(transform_functors_vec, eachrow(_partitioned_p_frees))]
        expression_domain_measure_func(_discrete_measure_vec)
    end

    # Closure for objective function: 
    function objective_f(p_frees_cand, ps) # Functions may be faster than higher order functions    
        _joint_law_pdm = joint_law_pdm(p_frees_cand)
        expectation(ouq_obj_f, _joint_law_pdm)
    end

    opt_f = OptimizationFunction(objective_f, adtype)
    opt_prob = OptimizationProblem(opt_f, _p_frees_cand, (); lb=fill(1e-5, total_num_decision_vars), ub=ones(total_num_decision_vars), kwargs...)
    debug_info = Dict{Symbol,Any}(
        :objective_f => objective_f,
        :decision_vars => _p_frees_vec,
        :decision_vars_cand => _p_frees_cand,
        :parammap => parammap,
        :obj_expression => obj_expression,
        :transform_functors_vec => transform_functors_vec,
        :partition => partition,
        :joint_law_pdm => joint_law_pdm
    )
    return opt_prob, debug_info
end
 =#

#= 
# TO CHECK
# Note: This only works for discrete measures not product discrete measures. 
function map_weights_supports_to_canonical_moments(
    discrete_measure_winkler,
    discrete_measure_cm,
)
    @assert isa(discrete_measure_winkler, DiscreteMeasure) &&
            isa(discrete_measure_cm, DiscreteMeasure) "This function only works for discrete measures not product discrete measures."
    weights_supports_dict = Dict(
        reduce(vcat, [discrete_measure_winkler.w, discrete_measure_winkler.x]) .=>
            reduce(vcat, [discrete_measure_cm.w, discrete_measure_cm.x]),
    )
    return weights_supports_dict
end

# Most likely delete: 
function extract_decision_vars(_discrete_measure_map)
    _vals = values(_discrete_measure_map)
    _weights = weights.(_vals)
    _supports = support.(_vals)

    # `get_variables` returns a set per expression; collect each set before
    # concatenating so the result is a flat variable list, not a vector of sets.
    _weights_vars = reduce(
        vcat,
        collect.(
            Symbolics.get_variables.(
                reduce(vcat, _weights; init=Num[]);
                is_atomic = ouq_is_atomic,
            ),
        );
        init = Any[],
    )
    _supports_vars = reduce(
        vcat,
        collect.(
            Symbolics.get_variables.(
                reduce(vcat, _supports; init=Num[]);
                is_atomic = ouq_is_atomic,
            ),
        );
        init = Any[],
    )
    # Should be `Num`s not `BasicSymbolic`s
    wrap.(unique(vcat(_weights_vars, _supports_vars)))
end =#
