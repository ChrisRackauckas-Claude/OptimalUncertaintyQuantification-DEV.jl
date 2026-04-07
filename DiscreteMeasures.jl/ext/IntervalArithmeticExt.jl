module IntervalArithmeticExt

using DiscreteMeasures, IntervalArithmetic

println("Load Ext")
function DiscreteMeasures.clamp_domain(x::Interval, lb, ub)
    bounds = interval(lb, ub)
    intersect_interval(x, bounds)
end

function DiscreteMeasures.clamp_weight(w::Interval{T}, maxw::T = one(T)) where {T}
    clamp_domain(w, zero(T), maxw)
end

end
