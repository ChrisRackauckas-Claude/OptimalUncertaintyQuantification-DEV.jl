using McCormick

struct McCormickLP{A, B} <: AbstractLBDRoutine
    alg::A  # Can be any alg compatible with Optimization.jl
    num_linearizations::B
end


# x is the query point: 
# Using differentiable McCormick relaxations: 
function propagate_McCormick(prob, host_set, x, N)
    MC_f_in = [MC{N,Diff}(x[j], host_set[j], j) for j in 1:N] # McCormick input objects for f. Create a McCormick object for each x dimension indexed by j.
    MC_g_in = [MC{N,Diff}(x[j], host_set[j], j) for j in 1:N] # McCormick input objects for f
    
    # Propagate McCormick objects through objective and constraint functions: 
    MC_f_out = prob.f(MC_f_in, prob.p) # Output McCormick. 
    MC_g_out = Vector{MC{N, Diff}}(undef, length(prob.lcons))
    
    prob.f.cons(MC_g_out, MC_g_in, prob.p)

    return MC_f_out, MC_g_out
end

function construct_MC_LBP(prob, host_set, num_linearizations::Int64)
    N = length(prob.u0)
    M = length(prob.lcons)
    # Assume we use the same linearization points for convexifying the constraints and the objective
    LBP_linpoints = LinRange(inf.(host_set), sup.(host_set), num_linearizations)

    MC_f_out_vec = Vector{MC{N, Diff}}(undef, num_linearizations) # Potentially try Core.Compiler.return_type
    MC_g_out_vec = Vector{Vector{MC{N, Diff}}}(undef, num_linearizations)

    for i in 1:num_linearizations # i indexes the number of linearizations
        MC_f_out_vec[i], MC_g_out_vec[i] = propagate_McCormick(prob, host_set, LBP_linpoints[i], N)
    end
    
    # 1. Objective function: 
    obj_f(x, p) = x[end]
    # Formulate LP. x[N+1] where x[N+1] is the `η`

    # 2. Closure for the constraint function: 
    cons = function(res, x, p)
        res = Vector{Float64}(undef, num_linearizations + 2*M*num_linearizations)
        x_orig = x[1:end-1]
        for i in 1:num_linearizations
            # 1:num_linearizations are the constraints in f
            res[i] = MC_f_out_vec[i].cv + MC_f_out_vec[i].cv_grad' * (x_orig .- LBP_linpoints[i]) - x[end]
            
            # TODO: Can potentially put the constraint equations separately incase we want different numbers of linearizations: 
            # g <= ucons
            for k in 1:M # k indexes the number of constraints
                res[1 + (i-1)*2M + k] = MC_g_out_vec[i][k].cv + MC_g_out_vec[i][k].cv_grad' * (x_orig .- LBP_linpoints[i])# - prob.ucons[k]
                
                getproperty.(MC_g_out_vec[i], :cv) + reduce(hcat, getproperty.(MC_g_out_vec[i], :cv_grad))'  * (x_orig .- LBP_linpoints[i])# .- prob.ucons)
                res, getproperty.(MC_g_out_vec[i], :cc) + reduce(hcat, getproperty.(MC_g_out_vec[i], :cc_grad))'  * (x_orig .- LBP_linpoints[i])# .+ prob.lcons)
            end
        end
    end

    u0 = collect(mid(host_set))
    push!(u0, MC_f_out_vec[1].Intv.hi)
    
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
        return SubProblemSolution(OPTIMAL, only(sol_lbd.objective), sol_lbd.u[1:end-1])
    end
    return DefaultSubProblemSolution()
end




