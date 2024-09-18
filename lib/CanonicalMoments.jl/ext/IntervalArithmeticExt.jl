module IntervalArithmeticExt

using CanonicalMoments, IntervalArithmetic, Polynomials
import IntervalRootFinding

println("Loading ext...")

function CanonicalMoments.poly_roots(coeff::AbstractVector{Interval}, lb, ub, kwargs...)
    P = Polynomial(coeff)
    ∂P = Polynomials.derivative(P, 1)

    IntervalRootFinding.roots(
        x->P(x), 
        x->∂P(x), 
        lb..ub, 
        # kwarg...
        newton,
        1e-2
    )
end


function CanonicalMoments.domain_restrict(roots::AbstractVector{T}, lb::T, ub::T) where T<:Interval
    roots = filter(r -> r.hi ≥ lb.lo && r.lo ≤ ub.hi , roots)
    map(roots) do r
        lower = max(r.lo, lb.lo)
        upper = min(r.hi, ub.hi)
        Interval(lower, upper)
    end
end
    
end