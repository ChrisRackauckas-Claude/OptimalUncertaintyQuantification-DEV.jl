struct IntervalLBD <: AbstractLBDRoutine end

# IntervalLBD does not construct a new OptimizationProblem
# TODO: Is the .hi useful at all?
function get_LBD(prob, host_set, ::IntervalLBD)
    lbd_i, ubd_i = prob.f(host_set, prob.p).lo, prob.f(host_set, prob.p).hi
    @debug "LBD_i: $(lbd_i)"
    return SubProblemSolution(; retcode = OPTIMAL, bound = lbd_i, solution = NaN)
end
