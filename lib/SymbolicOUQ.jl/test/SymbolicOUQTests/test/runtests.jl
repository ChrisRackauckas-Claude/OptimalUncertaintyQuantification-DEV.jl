using SymbolicOUQ
using Test
import SymbolicOUQ: extract_decision_vars, map_weights_supports_to_canonical_moments
# Load problems: 
include(joinpath(@__DIR__, "../../Problems/all_problems.jl"))

# Test correctness of canonical moments reduction: 
ENV["JULIA_DEBUG"] = @__MODULE__

for name in keys(expectation_canonical_moments_problems_analytic)
    @debug "Testing $name"
    ouq_sys_winkler = expectation_winkler_problems[name]
    ouq_prob_winkler = OUQProblem(ouq_sys_winkler, JuMPModel(), Symbolic())
    _discrete_measure_map_winkler = ouq_prob_winkler.debug_info[:_discrete_measure_map]
    #induced_discrete_measure_winkler = ouq_prob_winkler.debug_info[:induced_discrete_measure]

    #=     ouq_sys_cm = expectation_canonical_moments_problems[name]
        ouq_prob_cm = OUQProblem(ouq_sys_cm, OptimizationModel(), Symbolic()); FIXME for CM without analytic expressions should still work with substitute=#

    ouq_sys_cm_analytic = expectation_canonical_moments_problems_analytic[name]
    ouq_prob_cm_analytic = OUQProblem(ouq_sys_cm_analytic, OptimizationModel(), Symbolic());
    _discrete_measure_map_cm_analytic =
        ouq_prob_cm_analytic.debug_info[:_discrete_measure_map]
    #induced_discrete_measure_cm_analytic = ouq_prob_cm_analytic.debug_info[:induced_discrete_measure]

    @info "     Testing canonical moments analytic - OptimizationModel against Winkler extremal measures"
    weights_supports_dict = Dict{Num,Num}()
    for group_name in keys(_discrete_measure_map_winkler)
        weights_supports_dict = merge(
            weights_supports_dict,
            map_weights_supports_to_canonical_moments(
                _discrete_measure_map_winkler[group_name],
                _discrete_measure_map_cm_analytic[group_name],
            ),
        )
    end

    p_frees_vars = ouq_prob_cm_analytic.debug_info[:decision_vars]
    num_p_free_candidates = 10
    p_frees_candidates_mat = rand(length(p_frees_vars), num_p_free_candidates)
    #@debug "weights_supports_dict: $weights_supports_dict"

    for i = 1:num_p_free_candidates
        p_free_candidate_dict = Dict(p_frees_vars .=> p_frees_candidates_mat[:, i])
        obj_cm_analytic = substitute(
            ouq_prob_cm_analytic.debug_info[:reduced_objective],
            p_free_candidate_dict,
        )
        obj_winkler = substitute(
            substitute(
                ouq_prob_winkler.debug_info[:reduced_objective],
                weights_supports_dict,
            ),
            p_free_candidate_dict,
        )
        @debug "p_free_candidate_dict: $p_free_candidate_dict"
        @debug "obj_cm_analytic: $obj_cm_analytic"
        @debug "obj_winkler: $obj_winkler"
        @test isapprox(obj_cm_analytic, obj_winkler, atol = 0.01)
    end
    println("\n")

    @info "     Testing canonical moments analytic - JuMP against Winkler extremal measures"
    ouq_prob_cm_analytic_jump = OUQProblem(ouq_sys_cm_analytic, JuMPModel(), Symbolic())
    _discrete_measure_map_cm_analytic_jump =
        ouq_prob_cm_analytic_jump.debug_info[:_discrete_measure_map]
    weights_supports_dict = Dict{Num,Num}()
    for group_name in keys(_discrete_measure_map_winkler)
        weights_supports_dict = merge(
            weights_supports_dict,
            map_weights_supports_to_canonical_moments(
                _discrete_measure_map_winkler[group_name],
                _discrete_measure_map_cm_analytic[group_name],
            ),
        )
    end

    p_frees_vars = ouq_prob_cm_analytic_jump.debug_info[:decision_vars]
    num_p_free_candidates = 10
    p_frees_candidates_mat = rand(length(p_frees_vars), num_p_free_candidates)
    #@debug "weights_supports_dict: $weights_supports_dict"

    for i = 1:num_p_free_candidates
        p_free_candidate_dict = Dict(p_frees_vars .=> p_frees_candidates_mat[:, i])
        obj_cm_analytic = substitute(
            ouq_prob_cm_analytic.debug_info[:reduced_objective],
            p_free_candidate_dict,
        )
        obj_winkler = substitute(
            substitute(
                ouq_prob_winkler.debug_info[:reduced_objective],
                weights_supports_dict,
            ),
            p_free_candidate_dict,
        )
        @debug "p_free_candidate_dict: $p_free_candidate_dict"
        @debug "obj_cm_analytic: $obj_cm_analytic"
        @debug "obj_winkler: $obj_winkler"
        @test isapprox(obj_cm_analytic, obj_winkler, atol = 0.01)
    end
    println("\n")
end

@testset "Canonical moments multivariate" begin
    include("canonical_moments/test_canonical_moments.jl")
end
