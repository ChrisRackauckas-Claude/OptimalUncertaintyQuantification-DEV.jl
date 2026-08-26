module IntervalArithmeticExt

import DiscreteMeasures: clamp_domain, clamp_weight
import IntervalArithmetic: Interval, intersect_interval, interval

function clamp_domain(x::Interval, lb, ub)
    bounds = interval(lb, ub)
    intersect_interval(x, bounds)
end

function clamp_weight(w::Interval{T}, maxw::T = one(T)) where {T}
    clamp_domain(w, zero(T), maxw)
end

end
