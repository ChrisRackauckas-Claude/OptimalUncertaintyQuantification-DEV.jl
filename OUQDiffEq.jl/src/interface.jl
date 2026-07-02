# OUQDiffEq interface: extends OUQBase.construct_optimization_problem for IVP
# models using an explicit flowmap algorithm instead of untyped metadata.
#
# Restrictions:
# 1. Only single time slice allowed (extracted from EvalAt in the objective).
# 2. Only initial conditions can be uncertain. The mapping is specified in OUQIVPModel.u0map.
# 3. OUQIVPModel.problem must be an ODEProblem built from an ODESystem.

"""
    AbstractOUQFlowmapAlgorithm

Marker type for algorithms that evaluate or enclose the IVP flow map
`u0 -> u(t)`. The flow map itself is induced by the IVP model, objective time,
and this algorithm.
"""
abstract type AbstractOUQFlowmapAlgorithm end

"""
    ReachabilityFlowmapAlgorithm(alg)

Algorithm wrapper for enclosing the IVP solution map with a reachability
method such as `TMJets`. This replaces the old loose
`metadata[:range_bounding_alg]`-style coupling with an explicit object stored
on `OUQIVPModel`.

!!! warning "Approximate flowmap surrogate"
    Point-evaluating the TMJets flowpipe in the initial-condition variables is
    NOT a certified flowmap query: the TaylorModel remainder validates the time
    direction, but the flowmap's spatial polynomial truncation is not covered.
    Measured on the slotine problem, containment violations grow from ~1e-10 at
    the domain center to O(radius^(orderQ+1)) at the corners (5e-3 for
    orderQ = 2; 5e-5 for orderQ = 4 with abstol = 1e-10, non-adaptive). Raise
    `orderQ`/tighten `abstol` for accuracy; for certified per-support bounds use
    `PointwiseSolveFlowmapAlgorithm` (exact up to ODE-solver tolerances) or a
    future validated-per-support mode. The sense-conservative resolvers in the
    optimization layer are exact *relative to this surrogate*.
"""
struct ReachabilityFlowmapAlgorithm{A} <: AbstractOUQFlowmapAlgorithm
    "Reachability algorithm used to enclose `u0 -> u(t)`."
    alg::A
end

"""
    PointwiseSolveFlowmapAlgorithm(alg; kwargs...)

Algorithm wrapper for evaluating `u0 -> sol(t)` by solving the ODE for each
support point of the candidate measure (no reachability machinery). `alg` is the
ODE solver (e.g. `Rodas5P()`); keyword arguments are forwarded to each `solve`.
"""
struct PointwiseSolveFlowmapAlgorithm{A,K} <: AbstractOUQFlowmapAlgorithm
    "ODE solver algorithm used for pointwise flowmap evaluations."
    alg::A
    "Keyword arguments forwarded to the pointwise ODE solve."
    kwargs::K
end

function PointwiseSolveFlowmapAlgorithm(alg; kwargs...)
    solve_kwargs = (; kwargs...)
    return PointwiseSolveFlowmapAlgorithm{typeof(alg),typeof(solve_kwargs)}(alg, solve_kwargs)
end

"""
    OUQIVPModel(system::ModelingToolkit.AbstractSystem; u0map, tspan, flowmap_alg)
    OUQIVPModel(problem::ODEProblem; u0map, flowmap_alg)

Typed model object for dynamic OUQ initial-value problems. It stores the
compiled ODE problem, the map from ODE states to primitive random variables or
deterministic initial values, and the flowmap algorithm used to obtain
observables at objective times.
"""
struct OUQIVPModel{P<:ODEProblem,U,F<:AbstractOUQFlowmapAlgorithm}
    "SciML ODE problem built from the ModelingToolkit system."
    problem::P
    "Map from ODE state variables to random variables or deterministic initial values."
    u0map::U
    "Algorithm used to evaluate or enclose the IVP flow map."
    flowmap_alg::F
end

# Signature is AbstractSystem: on MTK v11 `System(...)` is not a subtype of the
# deprecated `ODESystem` shim (an abstract IntermediateDeprecationSystem), so the
# old `system::ODESystem` annotation could never match user models.
function OUQIVPModel(
    system::ModelingToolkit.AbstractSystem;
    u0map,
    tspan,
    flowmap_alg::AbstractOUQFlowmapAlgorithm,
)
    ssys = mtkcompile(system)
    ode_u0map = Dict()
    for (k,v) in u0map
        if v isa Num # uncertain
            lb, ub = ModelingToolkit.getbounds(v)
            isfinite(lb) && isfinite(ub) || throw(ArgumentError("Uncertain initial value $k should have bounds"))
            ode_u0map[k] = 0.5 * (lb + ub)
        else
            ode_u0map[k] = v
        end 
    end
    problem = ODEProblem(ssys, ode_u0map, tspan)
    return OUQIVPModel(problem, u0map, flowmap_alg)
end

function OUQIVPModel(
    problem::ODEProblem;
    u0map,
    flowmap_alg::AbstractOUQFlowmapAlgorithm,
)
    return OUQIVPModel(problem, u0map, flowmap_alg)
end