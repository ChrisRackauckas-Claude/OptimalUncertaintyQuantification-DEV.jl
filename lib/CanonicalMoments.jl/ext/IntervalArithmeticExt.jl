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


function CanonicalMoments.weight_restrict(w::Interval{T}) where T
    _w = if w.lo < 0
        Interval(0, w.hi)
    else
        w
    end

    if _w.hi > 1
        Interval(_w.lo, 1)
    else
        _w
    end
end
    
    
end