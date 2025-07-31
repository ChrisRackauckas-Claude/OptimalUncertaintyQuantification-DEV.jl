using CanonicalMoments, ModelingToolkit
using SymbolicOUQ
import SymbolicOUQ: get_ordered_group_names

include(joinpath(@__DIR__, "../../../Problems/all_problems.jl"))

_raw_moments_map = raw_moments_map(ouq_sys)
_p_free_map = p_free_map(ouq_sys)
_p_frees_vec = reduce(vcat, values(_p_free_map))
#_p_frees_cand = fill(0.5, length(_p_frees_vec))

#= _p_frees_cand = 
[
    0.1517289712646933
    0.003990764964508416
    0.9999999999993479
    0.9999999999996655
    0.5389799151214594
    0.3174751204827855
    0.004014674669389686
    1.7037539298238084e-11
    0.672737251873815
    0.8962757501909716
    0.3346769275229455
    0.3333333333378328
] =#

_p_frees_cand = [
    0.1
    0.1
    0.1
    0.2
    0.2
    0.2
    0.3
    0.3
    0.3
    0.4
    0.4
    0.4
]

parammap = Dict(k => ModelingToolkit.getdefault(k) for k in ouq_sys.parameters)

extract_condition_rule = @rule ℙ(~condition) => ~condition
condition = substitute(
    simplify(ouq_sys.objective._obj; rewriter = extract_condition_rule),
    parammap,
)
obj_expression = condition

group_names = get_ordered_group_names(obj_expression, ouq_sys; ensure_singleton = false)
constituent_random_variables = reduce(
    vcat,
    ouq_sys.admissible_set.random_variable_map[group_name] for group_name in group_names
)
num_groups = length(group_names)

joint_law_pdm =
    (discrete_measure_vec) ->
        ProductDiscreteMeasure([discrete_measure_vec[i] for i = 1:num_groups])

group_num_decision_vars = map(length, values(_p_free_map))
total_num_decision_vars = sum(group_num_decision_vars)

partition =
    (p_frees_cand) -> transpose(
        reshape(p_frees_cand, group_num_decision_vars[1], length(group_num_decision_vars)),
    )

transform_functors_vec = map(DiscreteMeasureTransform1, values(_raw_moments_map))

_partitioned_p_frees = partition(_p_frees_cand)
_discrete_measure_vec =
    [f(row) for (f, row) in zip(transform_functors_vec, eachrow(_partitioned_p_frees))]
_joint_law_pdm = joint_law_pdm(_discrete_measure_vec)

ouq_obj_f =
    (rand_var_vec) ->
        Symbolics.evaluate(condition, Dict(constituent_random_variables .=> rand_var_vec))
expectation(ouq_obj_f, _joint_law_pdm)





# AG version: 

using CanonicalMoments

function _H(Q, Ks, Zv, Zm)
    return (Q / (300.0 * Ks * √((Zm - Zv) / 5000.0)))^(3.0 / 5.0)
end

_H(X) = _H(X...)
_H_prob(X) = Int(isless(2.0, _H(X)))

lb = [160, 12.55, 49.0, 54.0]    # lower bounds on random variables
ub = [3580.0, 47.45, 51.0, 55.0]  # upper bounds on random variables

#= raws = [
    [1320.42, 2.1632e6, 4.18e9], # Q, 1,2, 3 raw moments
    [30., 949.137, 31422.3], #Ks
    [50., 7501/3., 125050.], #Zv
    [54.5, 8911/3., 647569/4.] #Zm
] =#

raws = [
    [1320.42, 2.1632e6], # Q, 1,2, 3 raw moments
    [30.0, 949.137], #Ks
    [50.0, 7501/3.0], #Zv
    [54.5, 8911/3.0], #Zm
]

raw_seqences = RawMomentSequence.(raws, lb, ub)
transforms = DiscreteMeasureTransform1.(raw_seqences)

p_frees = fill.([0.1, 0.2, 0.3, 0.4], length.(raws) .+ 1)

#= p_frees = [
    [0.1517289712646933, 0.003990764964508416, 0.9999999999993479],
    [0.9999999999996655, 0.5389799151214594, 0.3174751204827855],
    [0.004014674669389686, 1.7037539298238084e-11, 0.672737251873815],
    [0.8962757501909716, 0.3346769275229455, 0.3333333333378328]
] =#

#= p_frees = [
    [0.1, 0.1, 0.1],
    [0.2, 0.2, 0.2],
    [0.3, 0.3, 0.3],
    [0.4, 0.4, 0.4]
] =#

#support_alg = EigvalSupportAlg()
#weight_alg = PolyWeightAlg()

support_alg = EigvalSupportAlg()
weight_alg = EigvecWeightAlg()

independent_μs = map(transforms, p_frees) do t, p
    t(p; support_alg, weight_alg)
end

joint_μ = ProductDiscreteMeasure(independent_μs)

# check raw moments match constraints
#= map(enumerate(raws)) do (i, rawsi)
    map(enumerate(rawsi)) do (k, c)
        expectation(x->x[i]^k, joint_μ) ≈ c
    end |> all
end |> all =#

expectation(_H_prob, joint_μ)



# %%





function objective(x, params)
    support_alg = params.support_alg
    weight_alg = params.weight_alg
    nvars = params.nvars_part

    #ugly... need better to partition x for each sub problem
    _x = copy(x)
    independent_μs = map(enumerate(params.transforms)) do (i, t)
        p_free = eltype(x)[]

        for _ = 1:nvars[i]
            push!(p_free, popfirst!(_x))
        end
        t(p_free; support_alg, weight_alg)
    end
    μ = ProductDiscreteMeasure(independent_μs)
    expectation(H, μ)
end

F = OptimizationFunction(objective, Optimization.AutoForwardDiff())

nvars_part = length.(raws) .+ 1
nvars = sum(nvars_part)
u0 = fill(1/2, nvars)
params = (; transforms, support_alg, weight_alg, nvars_part)
prob = OptimizationProblem(F, u0, params, lb = zeros(nvars), ub = ones(nvars))
@time sol = solve(prob, NelderMead())
sol.objective

# reconstruct measure
_x = copy(sol.u)
independent_μs = map(enumerate(params.transforms)) do (i, t)
    p_free = eltype(_x)[]

    for _ = 1:nvars_part[i]
        push!(p_free, popfirst!(_x))
    end
    t(p_free; support_alg, weight_alg)
end
μ = ProductDiscreteMeasure(independent_μs)



name = "Flood full independent"
ouq_sys = probability_canonical_moments_problems[name]
ouq_prob = OUQProblem(ouq_sys, OptimizationModel(), Oracle())

objective_f = ouq_prob.debug_info[:objective_f]
obj_val = objective_f(
    [
        0.1
        0.1
        0.1
        0.2
        0.2
        0.2
        0.3
        0.3
        0.3
        0.4
        0.4
        0.4
    ],
    [],
)

@test isapprox(obj_val, 0.6897, atol = 0.01)
