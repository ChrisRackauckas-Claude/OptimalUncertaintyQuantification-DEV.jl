module CanonicalMoments2

using Polynomials, PolynomialRoots

import Base.isapprox
import Statistics: mean

_typed_eachindex(x::Tuple) = ntuple(+, length(x))
_typed_eachindex(x) = eachindex(x)

_tuple_isapprox(a, b; kwargs...) = isapprox(a,b; kwargs...)
_tuple_isapprox(a::𝕋, b::𝕋; kwargs...) where {𝕋 <: Tuple} = isapprox(collect(a), collect(b); kwargs...)


abstract type AbstractMomentSequence end
abstract type AbstractCompactSupportMomentSequence <: AbstractMomentSequence end

struct RawMomentSequence{𝕋} <: AbstractMomentSequence
    moments::𝕋
end

struct UnitIntervalRawMomentSequence{𝕋, 𝕃, 𝕌} <: AbstractCompactSupportMomentSequence
    moments::𝕋
    lb::𝕃
    ub::𝕌
    function UnitIntervalRawMomentSequence(moments::𝕋, lb::𝕃, ub::𝕌) where {𝕋, 𝕃, 𝕌}
        _verify_bounds(lb, ub)
        new{𝕋, 𝕃, 𝕌}(moments, lb, ub)
    end
end

struct CentralMomentSequence{𝕋} <: AbstractMomentSequence
    moments::𝕋
end

struct CanonicalMomentSequence{𝕋, 𝕃, 𝕌} <: AbstractCompactSupportMomentSequence
    moments::𝕋
    lb::𝕃
    ub::𝕌
    function CanonicalMomentSequence(moments::𝕋, lb::𝕃, ub::𝕌) where {𝕋, 𝕃, 𝕌}
        _verify_bounds(lb, ub)
        new{𝕋, 𝕃, 𝕌}(moments, lb, ub)
    end
end

function RawMomentSequence(cms::CentralMomentSequence, μ)
    RawMomentSequence(
        _sequence_center_transform(moments(cms), μ, 0)
    )
end

function RawMomentSequence(nrms::UnitIntervalRawMomentSequence)
    RawMomentSequence(
        _normed2raw(moments(nrms), lbound(nrms), ubound(nrms))
    )
end

function CentralMomentSequence(rms::RawMomentSequence)
    m = moments(rms)
    μ = mean(rms)
    CentralMomentSequence(
        _sequence_center_transform(m, 0, μ)
    )
end

function UnitIntervalRawMomentSequence(rms::RawMomentSequence, lb, ub)
   nrm = _raw2normed(moments(rms), lb, ub)
   UnitIntervalRawMomentSequence(nrm, lb, ub)
end

function UnitIntervalRawMomentSequence(cms::CentralMomentSequence, μ, lb, ub)
    UnitIntervalRawMomentSequence(
        RawMomentSequence(cms, μ),
        lb,
        ub
    )
end

function CanonicalMomentSequence(nrms::UnitIntervalRawMomentSequence)
    CanonicalMomentSequence(
        _normed2canonical(moments(nrms)),
        lbound(nrms),
        ubound(nrms)
    )
end

function CanonicalMomentSequence(rms::RawMomentSequence, lb, ub)
    CanonicalMomentSequence(
        UnitIntervalRawMomentSequence(rms, lb, ub)
    )
end

# Dette Corrollary 1.3.4
function issymmetric(cms::CanonicalMomentSequence; kwargs...)
    odd_moments = @views moments(cms)[1:2:end]
    all(≈(1/2; kwargs...), odd_moments)
end

mean(rms::RawMomentSequence) = first(moments(rms))

moments(m::AbstractMomentSequence) = m.moments
order(seq::AbstractMomentSequence) = length(moments(seq))

lbound(m::AbstractCompactSupportMomentSequence) = m.lb
ubound(m::AbstractCompactSupportMomentSequence) = m.ub

function isapprox(a::𝕋, b::𝕋; kwargs...) where 𝕋 <: AbstractMomentSequence
    _tuple_isapprox(moments(a), moments(b); kwargs...)
end

function isapprox(a::𝕋, b::𝕋; kwargs...) where 𝕋 <: AbstractCompactSupportMomentSequence
    _tuple_isapprox(moments(a), moments(b); kwargs...) && lbound(a) == lbound(b) && ubound(a) == ubound(b)
end

_verify_bounds(lb, ub) = @assert lb < ub "Lower bound must be less than the upper bound"

"""
    _moment_center_transform(n, a, b)

Transform from moment sequence about `a` to moment sequence about `b`. See [link](https://en.wikipedia.org/wiki/Moment_(mathematics)#Transformation_of_center)
"""
function _moment_center_transform(sequence, a, b)
    n = length(sequence)
    mapreduce(+, 1:n; init = (a-b)^n) do i
        binomial(n, i) * sequence[i] * (a-b)^(n-i)
    end
end

function _sequence_center_transform(sequence, a, b)
    map(_typed_eachindex(sequence)) do n
        @views _moment_center_transform(sequence[1:n], a, b)
    end
end

# Dette eq 1.3.5, $c_n$
function _raw2normed(moments, lb, ub)
    map(moments, _typed_eachindex(moments)) do _, n
        s = mapreduce(+, 1:n, moments) do j, mj
            binomial(n, j) * (-lb)^(n - j) * mj
        end
        (s + (-lb)^n) / (ub - lb)^n   #0th moment
    end
end

# Dette eq 1.3.5, $b_n$
function _normed2raw(moments, lb, ub)
    map(moments, _typed_eachindex(moments)) do _, n
        s = mapreduce(+, 1:n, moments) do j, mj
            binomial(n, j) * (ub - lb)^j * lb^(n - j) * mj
        end
        # (s + (-lb)^n) / (ub - lb)^n
        s + lb^n
    end
end

# TODO improve container type
function _normed2canonical(nrms)
    N = length(nrms)
    if N == 1
        [first(nrms)]
    elseif N == 2
        [first(nrms), _p2(nrms)] 
    else
        QD(nrms)
    end

end

function _p2(c1, c2)
    return (c2 - c1^2) / (c1 * (1 - c1))
end
_p2(c) = _p2(c...)


"""
    QD(c::Vector)

Compute the canonical moments from raw (normalized) moments. Ported directly from Jerome Stenger's code.

# Arguments
- `c::Vector`: normalized raw moments
   """
function QD(c)
    c̄ = vcat(1, c)
    rg = length(c)
    Mat = [zeros(rg), [c̄[i+1] / c̄[i] for i in 1:(rg)]]
    for i in 3:(rg+1)
        if i % 2 == 1
            push!(Mat, [Mat[i-1][t+1] - Mat[i-1][t] + Mat[i-2][t+1] for t in 1:(length(Mat[i-1]) - 1)])
        else
            push!(Mat, [Mat[i-1][t+1] / Mat[i-1][t] * Mat[i-2][t+1] for t in 1:(length(Mat[i-1]) - 1)])
        end
    end
    # for i in eachindex(Mat)
    #     println("$(Mat[i])\n")
    # end
    ζ = [Mat[i][1] for i in 2:(length(Mat))]
    # @show ζ
    p = similar(ζ)
    p[1] = ζ[1]
    for i in 2:(length(ζ))
        p[i] = ζ[i] / (1 - p[i-1])
    end
    return p
end

struct DiscreteMeasureTransform{ℝ, ℂ}
    rm_seq::ℝ
    cm_seq::ℂ
    function DiscreteMeasureTransform(rm_seq::ℝ, cm_seq::ℂ) where {ℝ <: RawMomentSequence, ℂ <: CanonicalMomentSequence}
         new{ℝ, ℂ}(rm_seq, cm_seq)
    end
end

function DiscreteMeasureTransform(rm_seq::RawMomentSequence, lb, ub)
    DiscreteMeasureTransform(
        rm_seq,
        CanonicalMomentSequence(rm_seq, lb, ub)
    )
end

function (dmt::DiscreteMeasureTransform)(p_free, args...; kwargs...)
    rms = dmt.rm_seq
    cms = dmt.cm_seq

    N = order(cms)
    @assert length(p_free) ≤ N + 1 

    pn = vcat(moments(cms), p_free)
    cms_free = CanonicalMomentSequence(pn, lbound(cms), ubound(cms))

    P = orthopoly(cms_free)
    _coeffs = Complex.(coeffs(P))
    x = PolynomialRoots.roots(_coeffs, args...; kwargs...)#poly_roots(P, lbound(cms), ubound(cms))
    @assert all(abs.(imag.(x)) .< 1e-6) "Complex Roots, Real expected"
    x = real(x)
    w = _position_to_weight(x, moments(rms))

    x, w
end

_base_length(p) = Int(floor((length(p) - 1) / 2))

function orthopoly(cms::CanonicalMomentSequence)
    l = lbound(cms)
    u = ubound(cms)
    p = moments(cms)
    _make_poly(l, u, p)
end

function _make_poly(l, u, p::Vector{T}) where T
    N = _base_length(p)
    ζ_ = ζ(p)
    P = Vector{Polynomial{T}}(undef, N + 2)
    P[1] = 1
    P[2] = Polynomial([-l - (u - l) * ζ_[1], 1])  # NOTE: this was missing from @stenger2020optimal but matches his code
    for k in 1:N
        ak = -ζ_[2*k-1] * ζ_[2*k] * (u - l)^2
        bk = Polynomial([-l - (ζ_[2*k] + ζ_[2*k+1]) * (u - l), 1])
        P[k+2] = bk * P[k+1] + ak * P[k]
    end
    P[end]
end

function ζ(p)
    ζ_ = similar(p)
    ζ_[1] = p[1]  # confirmed via Stenger's implementation: https://github.com/JeromeStenger/canonicalOUQ/blob/4abc16e7a4a2ffd003d93e5c70adc806f06eb4dc/CanonicalTools.py#L60
    for i in 2:length(p)
        # ζ_[i] = (1 - p[i]) * p[i-1] # from @stenger2020optimal, pg.7
        ζ_[i] = (1 - p[i-1]) * p[i] # from @stenger2020optimal, pg.5 "We also introduce...", also from @stenger2018optimal, pg. 7
        # ζ relation confirmed via Stenger's implementation: https://github.com/JeromeStenger/canonicalOUQ/blob/4abc16e7a4a2ffd003d93e5c70adc806f06eb4dc/CanonicalTools.py#L62
    end
    return ζ_
end

function _make_linear_system(x, c)
    N = length(c)
    # @show N
    As = vcat(transpose([x.^j for j in 1:N])...)
    # @show As
    A = vcat(ones(N + 1)', As)
    b = vcat(1, c)
    return A, b
end

function _position_to_weight(x, c)
    A, b = _make_linear_system(x, c)
    w = A\b
    # weight_restrict.(x)
end






# struct CanonicalMomentTransform{𝕃, 𝕌, 𝕄}
#     lb::𝕃
#     ub::𝕌
#     normalized_moments::𝕄

#     function CanonicalMomentTransform(lb::𝕃, ub::𝕌, mseq::RawMomentSequence{𝕄}) where {𝕃, 𝕌, 𝕄}
#         new{𝕃, 𝕌, 𝕄}(
#             lb, 
#             ub, 
#             _raw2normed(moments(mseq))
#         )
#     end
# end

# function CanonicalMomentTransform(lb, ub, μ, cms::CentralMomentSequence)
#     CanonicalMomentTransform(lb, ub, RawMomentSequence(cms, μ))
# end



# function (CM::CanonicalMomentTransform)(p_free)

# end








export RawMomentSequence, CentralMomentSequence, UnitIntervalRawMomentSequence, CanonicalMomentSequence
export moments, order, lbound, ubound, mean, orthopoly
export DiscreteMeasureTransform

# export CanonicalMomentTransform



end # module CanonicalMoments
