# OUQDiffEq interface: extends OUQBase.construct_optimization_problem for IVP
# models using an explicit flowmap strategy instead of untyped metadata.
#
# Restrictions:
# 1. Only single time slice allowed (extracted from EvalAt in the objective).
# 2. Only initial conditions can be uncertain. The mapping is specified in OUQIVPModel.u0map.
# 3. OUQIVPModel.system must be an ODESystem and remain so after MTK compilation.

"""
    AbstractOUQFlowmap

Marker type for strategies that evaluate or enclose the IVP flow map
`u0 -> u(t)`. The flow map is part of the dynamic OUQ model interface because
the objective is written over evolved observables rather than directly over
the primitive random variables.
"""
abstract type AbstractOUQFlowmap end

"""
    ReachabilityFlowmap(alg)

Flowmap strategy that encloses the IVP solution map with a reachability
algorithm such as `TMJets`. This replaces the old loose
`metadata[:range_bounding_alg]`-style coupling with an explicit object stored
on `OUQIVPModel`.
"""
struct ReachabilityFlowmap{A} <: AbstractOUQFlowmap
    "Reachability algorithm used to enclose `u0 -> u(t)`."
    alg::A
end

"""
    PointwiseSolveFlowmap(alg; kwargs...)

Flowmap strategy reserved for evaluating `u0 -> sol(t)` by solving an ODE for
each candidate initial condition. The type is part of the public interface now;
the optimisation internals still need a follow-up implementation for this
strategy.
"""
struct PointwiseSolveFlowmap{A,K} <: AbstractOUQFlowmap
    "ODE solver algorithm used for pointwise flowmap evaluations."
    alg::A
    "Keyword arguments forwarded to the pointwise ODE solve."
    kwargs::K
end

function PointwiseSolveFlowmap(alg; kwargs...)
    solve_kwargs = (; kwargs...)
    return PointwiseSolveFlowmap{typeof(alg),typeof(solve_kwargs)}(alg, solve_kwargs)
end

"""
    OUQIVPModel(system::ODESystem; u0map, tspan, flowmap)

Typed model object for dynamic OUQ initial-value problems. It stores the ODE
system, the map from ODE states to primitive random variables or deterministic
initial values, the integration time span, and the flowmap strategy used to
obtain observables at objective times.
"""
struct OUQIVPModel{S,U,T,F<:AbstractOUQFlowmap}
    "ModelingToolkit ODE system whose states appear in `EvalAt` objectives."
    system::S
    "Map from ODE state variables to random variables or deterministic initial values."
    u0map::U
    "Integration interval for the IVP."
    tspan::T
    "Strategy that evaluates or encloses the IVP flow map."
    flowmap::F
end

function OUQIVPModel(
    system::ODESystem;
    u0map,
    tspan,
    flowmap::AbstractOUQFlowmap,
)
    return OUQIVPModel(system, u0map, tspan, flowmap)
end