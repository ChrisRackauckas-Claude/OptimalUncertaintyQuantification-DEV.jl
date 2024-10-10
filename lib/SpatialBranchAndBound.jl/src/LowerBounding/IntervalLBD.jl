struct IntervalLBD <: AbstractLBDRoutine end

function get_LBD(prob, host_set, ::IntervalLBD)
    lbd_i, ubd_i = inf(prob.f(host_set, prob.p)), sup(prob.f(host_set, prob.p))
    @debug "LBD_i: $(lbd_i)"
    return SubProblemSolution(; retcode = OPTIMAL, bound = lbd_i, solution = NaN)
end
