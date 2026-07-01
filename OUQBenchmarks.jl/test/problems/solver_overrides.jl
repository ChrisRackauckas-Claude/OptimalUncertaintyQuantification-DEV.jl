# Shared per-combination solver selection for the static benchmarks
# (OUQBenchmarkBuilder `overrides`). Encodes the backend capabilities established
# in OUQBase (see OUQBase test/FloodProblem/Q_only.jl):
# - Winkler introduces hard equality constraints -> Ipopt for the Optimization
#   backends (BBO is box-constrained only); the Oracle formulation additionally
#   needs an AD backend for derivatives.
# - ℙ × Winkler × OptimizationLang is piecewise-constant (0/1 indicators) with
#   its optimum at an indicator jump: smooth solvers cannot attain the extremal
#   value (OUQBase warns at construction) -> skipped; the JuMP indicator-MIP is
#   the extremal-value backend for ℙ.
# - Stenger × OptimizationLang keeps the builder default (BBO): unconstrained
#   box-bounded problems.
# - Stenger × JuMPLang requires the algebraic PolyRoots/PolyWeight recovery
#   algorithms (eigen-based ones are numeric and error in OUQBase) -> skipped for
#   eigen-based; the CM-P ℙ MINLP is only solvable to an uncertified incumbent
#   within the time cap -> also skipped here (covered by OUQBase tests).
# All solver calls are capped at 100s.
using OUQBase
using Optimization
using JuMP, Ipopt, SCIP, OptimizationMOI, ForwardDiff

const IPOPT_OPTIMIZATION_SOLVER = OptimizationMOI.MOI.OptimizerWithAttributes(
    Ipopt.Optimizer,
    "print_level" => 0,
    "max_cpu_time" => 100.0,
)
const IPOPT_JUMP_SOLVER = JuMP.optimizer_with_attributes(
    Ipopt.Optimizer,
    "print_level" => 0,
    "max_cpu_time" => 100.0,
)
const SCIP_JUMP_SOLVER =
    JuMP.optimizer_with_attributes(SCIP.Optimizer, "limits/time" => 100.0)

is_algebraic_stenger(reduction_alg) =
    reduction_alg isa StengerCanonicalMoments &&
    reduction_alg.support_alg isa PolyRootsSupportAlg &&
    reduction_alg.weight_alg isa PolyWeightAlg

function static_solver_overrides(objective_name, reduction_alg, backend)
    if backend isa OptimizationLang
        if reduction_alg isa WinklerExtremalMeasures
            objective_name == :probability && return (;
                skip = true,
                skip_reason = "ℙ × Winkler × OptimizationLang is piecewise-constant in the supports; extremal values come from the JuMPLang indicator MIP",
            )
            return (;
                solver = IPOPT_OPTIMIZATION_SOLVER,
                solver_kwargs = (;),
                problem_kwargs = backend isa OptimizationLang{Oracle} ?
                                 (; adtype = AutoForwardDiff()) : (;),
            )
        end
        return nothing # Stenger × OptimizationLang: builder default (BBO)
    end
    if backend isa JuMPLang
        if reduction_alg isa StengerCanonicalMoments
            is_algebraic_stenger(reduction_alg) || return (;
                skip = true,
                skip_reason = "eigen-based canonical-moment recovery is numeric, not algebraic; unsupported by JuMPLang",
            )
            objective_name == :probability && return (;
                skip = true,
                skip_reason = "SCIP only reaches an uncertified incumbent on the CM-P ℙ MINLP within the time cap; covered by OUQBase tests",
            )
        end
        return objective_name == :probability ?
               (; solver = SCIP_JUMP_SOLVER, solver_kwargs = (;)) :
               (; solver = IPOPT_JUMP_SOLVER, solver_kwargs = (;))
    end
    return nothing
end
