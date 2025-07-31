using McCormick

struct McCormickLP{A,B} <: AbstractLBDRoutine
    alg::A  # Can be any alg compatible with Optimization.jl
    num_linearizations::B
end


# x is the query point: 
# Using differentiable McCormick relaxations: 
function propagate_McCormick(prob, host_set, x, N)
    MC_f_in = [MC{N,Diff}(x[j], host_set[j], j) for j = 1:N] # McCormick input objects for f. Create a McCormick object for each x dimension indexed by j.
    MC_g_in = [MC{N,Diff}(x[j], host_set[j], j) for j = 1:N] # McCormick input objects for f

    # Propagate McCormick objects through objective and constraint functions: 
    MC_f_out = prob.f(MC_f_in, prob.p) # Output McCormick. 
    num_cons = isnothing(prob.lcons) ? 0 : length(prob.lcons)
    MC_g_out = Vector{MC{N,Diff}}(undef, num_cons) # preallocate

    num_cons > 0 && prob.f.cons(MC_g_out, MC_g_in, prob.p)

    return MC_f_out, MC_g_out
end

function construct_MC_LBP(prob, host_set, num_linearizations::Int64)
    N = length(prob.u0)
    M = isnothing(prob.lcons) ? 0 : length(prob.lcons)
    # Assume we use the same linearization points for convexifying the constraints and the objective
    LBP_linpoints = LinRange(inf.(host_set), sup.(host_set), num_linearizations)

    MC_f_out_vec = Vector{MC{N,Diff}}(undef, num_linearizations) # Potentially try Core.Compiler.return_type
    MC_g_out_vec = Vector{Vector{MC{N,Diff}}}(undef, num_linearizations)

    for i = 1:num_linearizations # i indexes the number of linearizations
        MC_f_out_vec[i], MC_g_out_vec[i] =
            propagate_McCormick(prob, host_set, LBP_linpoints[i], N)
    end

    # 1. Objective function: 
    obj_f(x, p) = x[end]

    # Formulate LP. x[N+1] where x[N+1] is the `η`
    n_cvx_i = 2M+1 # Number of convexification constraints per linearization point
    n_cvx_all = n_cvx_i*num_linearizations # Total number of convexification constraints

    lcons = Vector{eltype(prob.u0)}() # fill(-Inf, n_cvx_all) eltype(prob.lcons) doesn't work because of unconstrained `nothing` case.
    ucons = Vector{eltype(prob.u0)}() # zeros(n_cvx_all)

    # 2. Closure for the constraint function: 
    cons = function (res, x, p)
        #res = Vector{Float64}(undef, n_cvx_all)
        res_loc = Vector{eltype(res)}()

        x_orig = x[1:(end-1)]

        for i = 1:num_linearizations
            # 1:num_linearizations are the constraints in f
            push!(
                res_loc,
                MC_f_out_vec[i].cv +
                MC_f_out_vec[i].cv_grad' * (x_orig .- LBP_linpoints[i]) - x[end],
            )

            # TODO: Can potentially put the constraint equations separately incase we want different numbers of linearizations: 
            # g <= ucons
            for k = 1:M # k indexes the number of constraints
                push!(
                    res_loc,
                    MC_g_out_vec[i][k].cv +
                    MC_g_out_vec[i][k].cv_grad' * (x_orig .- LBP_linpoints[i]),
                )# - prob.ucons[k]

                push!(
                    res_loc,
                    MC_g_out_vec[i][k].cc +
                    MC_g_out_vec[i][k].cc_grad' * (x_orig .- LBP_linpoints[i]),
                )
            end
        end
        res .= res_loc
    end

    for i = 1:num_linearizations
        push!(lcons, -Inf)
        push!(ucons, 0.0)

        for k = 1:M # k indexes the number of constraints
            push!(lcons, -Inf)
            push!(ucons, prob.ucons[k])

            push!(lcons, prob.lcons[k])
            push!(ucons, +Inf)
        end
    end

    u0 = collect(mid(host_set))
    push!(u0, MC_f_out_vec[1].Intv.hi)

    lb, ub = collect(inf.(host_set)), collect(sup.(host_set))
    push!(lb, -Inf)
    push!(ub, Inf)

    # 3. Formulate the LP problem:
    MC_LP_fun = OptimizationFunction(obj_f, Optimization.AutoForwardDiff(); cons = cons)
    OptimizationProblem(MC_LP_fun, u0, prob.p; lb, ub, lcons, ucons)
end

function get_LBD(prob, host_set, LBD_routine::McCormickLP{A,B}) where {A,B}
    MC_LP_prob = construct_MC_LBP(prob, host_set, LBD_routine.num_linearizations)
    sol_lbd = solve(MC_LP_prob, LBD_routine.alg)
    if SciMLBase.successful_retcode(sol_lbd)
        @debug "LBD: $(only(sol_lbd.objective))"
        return SubProblemSolution(OPTIMAL, only(sol_lbd.objective), sol_lbd.u[1:(end-1)])
    end
    return DefaultSubProblemSolution()
end
