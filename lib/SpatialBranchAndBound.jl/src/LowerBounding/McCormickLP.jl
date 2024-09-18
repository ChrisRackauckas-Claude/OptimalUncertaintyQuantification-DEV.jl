using McCormick

struct McCormickLP{A, B} <: AbstractLBDRoutine
    alg::A  # Can be any alg compatible with Optimization.jl
    num_linearizations::B
end


# x is the query point: 
# Using differentiable McCormick relaxations: TODO: For some reason the 1D nonsmooth subgradient is not a vector.
function propagate_McCormick(prob, host_set, x, N)
    MC_vec = [MC{N,Diff}(x[i], host_set[i], i) for i in 1:N]
    return prob.f(MC_vec, prob.p)
end

# TODO: Fancier schemes for choosing the query points: 
function construct_MC_LBP(prob, host_set, num_linearizations::Int64)
    N = length(prob.u0)
    LBP_linpoints = LinRange(inf.(host_set), sup.(host_set), num_linearizations)
    f_MC_vec = propagate_McCormick.(Ref(prob), Ref(host_set), LBP_linpoints, Ref(N))

    # 1. Objective function: 
    # Formulate LP. x[N+1] where x[N+1] is the `η`
    obj_f(x, p) = x[end]

    # 2. Closure for the constraint function: 
    cons = function(res, x, p)
        x_orig = x[1:end-1]
        for i in 1:length(LBP_linpoints)
            res[i] = f_MC_vec[i].cv + f_MC_vec[i].cv_grad' * (x_orig .- LBP_linpoints[i]) - x[end]
        end
    end
    u0 = collect(mid(host_set))
    push!(u0, f_MC_vec[1].Intv.hi)
    
    lb, ub = collect(inf.(host_set)), collect(sup.(host_set))
    push!(lb, -Inf)
    push!(ub, Inf)

    # 3. Formulate the LP problem:
    MC_LP_fun = OptimizationFunction(obj_f, Optimization.AutoForwardDiff(); cons = cons)
    
    OptimizationProblem(MC_LP_fun, u0, prob.p; lcons = fill(-Inf, num_linearizations), ucons = zeros(num_linearizations), lb, ub) 
end

function get_LBD(prob, host_set, routine::McCormickLP{A, B}) where {A, B}
    MC_LP_prob = construct_MC_LBP(prob, host_set, routine.num_linearizations)
    sol_lbd = solve(MC_LP_prob, routine.alg)
    if SciMLBase.successful_retcode(sol_lbd)
        @debug "LBD: $(only(sol_lbd.objective))"
        #push!(Main.UBDP_refs[], (; _prob, sol_ubd)) 
        return SubProblemSolution(OPTIMAL, only(sol_lbd.objective), sol_lbd.u[1:end-1])
    end
    return DefaultSubProblemSolution()
end




