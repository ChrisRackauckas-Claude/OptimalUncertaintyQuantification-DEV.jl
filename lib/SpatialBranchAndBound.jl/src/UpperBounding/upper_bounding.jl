struct IntervalMidPoint <: AbstractUBDRoutine end

struct LocalNLP{A} <: AbstractUBDRoutine 
    alg::A # Can be any alg compatible with Optimization.jl
end

#= TODO: Is it necessary to have the wrapper? 
function get_UBD(prob::OptimizationProblem, routine::LocalNLP{A}) where{A}
    sol_ubd = solve(prob, routine.alg)
    if SciMLBase.successful_retcode(sol_ubd)
        @debug "UBD: $(only(sol_ubd.objective))"
    end
end =#

# Function without wrapper for any alg compatible with Optimization.jl
function get_UBD(prob::OptimizationProblem, host_set, alg)
    _prob = remake(prob; lb = inf.(host_set), ub = sup.(host_set), u0 = collect(mid(host_set)))
    sol_ubd = solve(_prob, alg)
    if SciMLBase.successful_retcode(sol_ubd)
        @debug "UBD: $(only(sol_ubd.objective))"
        #push!(Main.UBDP_refs[], (; _prob, sol_ubd)) 
        return SubProblemSolution(OPTIMAL, only(sol_ubd.objective), sol_ubd.u)
    end
    return DefaultSubProblemSolution()
end

function get_UBD(prob::OptimizationProblem, host_set, ::IntervalMidPoint)
    (isnothing(prob.lcons) && isnothing(prob.ucons)) || error("IntervalMidPoint does not support constrained problems")
    sol_u = mid(host_set)
    sol_ubd = prob.f(mid(host_set), prob.p)
    @debug "UBD: $(sol_ubd)"
    return SubProblemSolution(FEASIBLE, sol_ubd, sol_u)
end