module CanonicalMoments2

abstract type AbstractMomentSequence end

struct RawMomentSequence{𝕋} <: AbstractMomentSequence
    moments::𝕋
end

struct CentralMomentSequence{𝕋} <: AbstractMomentSequence
    moments::𝕋
end

function RawMomentSequence(cms::CentralMomentSequence, μ)
    RawMomentSequence(
        sequence_center_transform(moments(cms), μ, 0)
    )
end

function CentralMomentSequence(rms::RawMomentSequence)
    m = moments(rms)
    μ = first(m)
    RawMomentSequence(
        sequence_center_transform(m, 0, μ)
    )
end

moments(m::AbstractMomentSequence) = m.moments

"""
    moment_center_transform(n, a, b)

Transform from moment sequence about `a` to moment sequence about `b`
"""
function moment_center_transform(sequence, a, b)
    n = length(sequence)
    mapreduce(+, 1:n; init = (a-b)^n) do i
        binomial(n, i) * sequence[i] * (a-b)^(n-i)
    end
end

function sequence_center_transform(sequence, a, b)
    map(_typed_eachindex(sequence)) do n
        @views moment_center_transform(sequence[1:n], a, b)
    end
end



struct CanonicalMomentTransform{𝕃, 𝕌, 𝕄}
    lb::𝕃
    ub::𝕌
    normalized_moments::𝕄

    function CanonicalMomentTransform(lb::𝕃, ub::𝕌, mseq::RawMomentSequence{𝕄}) where {𝕃, 𝕌, 𝕄}
        new{𝕃, 𝕌, 𝕄}(
            lb, 
            ub, 
            norm_raw_moments(lb, ub, moments(mseq))
        )
    end
end

function CanonicalMomentTransform(lb, ub, μ, cms::CentralMomentSequence)
    CanonicalMomentTransform(lb, ub, RawMomentSequence(cms, μ))
end



function (CM::CanonicalMomentTransform)(p_free)

end

_typed_eachindex(x::Tuple) = ntuple(+, length(x))
_typed_eachindex(x) = eachindex(x)

function norm_raw_moments(lb, ub, moments)
    map(moments, _typed_eachindex(moments)) do m, j
        s = mapreduce(+, 1:j) do k
            binomial(j, k) * (-lb)^(j - k) * m
        end
        (s + (-lb)^j) / (ub - lb)^j
    end
end

function p2(c1, c2)
    return (c2 - c1^2) / (c1 * (1 - c1))
end
p2(c) = p2(c...)

"""
    QD_algorithm(c::Vector)

Compute the canonical moments from raw (normalized) moments. Ported directly from Jerome Stenger's code.

# Arguments
- `c::Vector`: normalized raw moments
   """
function QD_algorithm(c)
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
    ζ = [Mat[i][1] for i in 2:(length(Mat))]
    p = similar(ζ)
    p[1] = ζ[1]
    for i in 2:(length(ζ))
        p[i] = ζ[i] / (1 - p[i-1])
    end
    return p
end

function raw_to_canonical(lb, ub, moments, p_free)
    c̃ = norm__raw_moments(lb, ub, moments)
    N = length(c̃)
    if N == 1
        p_fixed = c̃[1] + 0*p_free[1] #0 * p needed to support TM to get correct type
    elseif N == 2
        p_fixed = [c̃[1], p2(c̃)] .+ 0*p_free[1] # needed for TM
    else
        p_fixed = QD_algorithm(c̃)  # TODO add TM support
    end
    p = vcat(p_fixed, p_free)
    return p
end


end # module CanonicalMoments
