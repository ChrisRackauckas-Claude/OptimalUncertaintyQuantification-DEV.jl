module IntervalEigenSolvers

using LinearAlgebra, IntervalArithmetic, IntervalLinearAlgebra
import LinearAlgebra: eigvals, eigvecs, normalize, normalize!

const SymMatrixUnion{T} = Union{Symmetric{T}, SymTridiagonal{T}}

abstract type AbstractIntervalEigenAlgorithm end

struct Hartman2021 <: AbstractIntervalEigenAlgorithm end
struct Singh2024 <: AbstractIntervalEigenAlgorithm end

const DEFAULT_EIGENVAL_ALG = Singh2024()
const DEFAULT_EIGENVEC_ALG = Singh2024()

function spectral_radius(A)
    maximum(sup ∘ abs, eigvals(A))  # sup required for interval matrices
end

function _pull_column(A::AbstractMatrix{T}, j) where T
    Aj = A[:, j]

    Â = Matrix{T}(undef, size(A)[1], size(A)[2]-1)
    count = 1
    for i = 1:size(A)[2]
        if i != j
            Â[:, count] .= A[:, i]
            count += 1
        end
    end
    Â, Aj
end

# eigvals(A::SymMatrixUnion{𝕋}, alg::AbstractIntervalEigenAlgorithm = DEFAULT_EIGENVAL_ALG) where {𝕋 <: Interval}= eigvals(alg, A)

eigvecs(A::SymMatrixUnion{𝕋}, alg::AbstractIntervalEigenAlgorithm  = DEFAULT_EIGENVEC_ALG) where {𝕋 <: Interval}= eigvecs(alg, A)
eigvecs(A::SymMatrixUnion{𝕋}, λ, alg::AbstractIntervalEigenAlgorithm  = DEFAULT_EIGENVEC_ALG) where {𝕋 <: Interval}= eigvecs(alg, A, λ)

function normalize(v::AbstractVector{𝕋}) where {𝕋 <: Interval}
    v̄ = copy(v)
    normalize!(v̄)
end

# Lemma 5.2 Singh, S., and Panda, G., “SVD Enclosure of a Class of Interval Matrices,” Information Sciences, Vol. 666, 2024, p. 120386. https://doi.org/10.1016/j.ins.2024.120386
function normalize!(v::AbstractVector{𝕋}) where {𝕋 <: Interval}
    β = map(v) do x
        if 0 ∈ x
            0
        else
            min(abs(inf(x)), abs(sup(x)))
        end
    end

    scale = Interval(norm(β, 2), norm(abs.(mid.(v)) + radius.(v), 2))
    v .= (v./scale) .∩ (-1..1)
end

# Eq 8 Thm 5.3 Singh, S., and Panda, G., “SVD Enclosure of a Class of Interval Matrices,” Information Sciences, Vol. 666, 2024, p. 120386. https://doi.org/10.1016/j.ins.2024.120386
function normalize2(A::SymMatrixUnion{𝕋}, λs::AbstractVector{𝕋}, k::Integer; eigvalalg = Singh2024()) where {𝕋 <: Interval}
    θ = map(eachindex(λs)) do j
        Mj = Symmetric(A[1:end .!= j, 1:end .!= j])
        μ = eigvals(eigvalalg, Mj)

        num = mapreduce(*, μ) do μi
            max(
                abs(inf(λs[k]) - sup(μi)),
                abs(sup(λs[k]) - inf(μi))
            )
        end

        den = mapreduce(*, eachindex(λs)) do i
            (i == k) ? (return 1) : nothing
            min(
                abs(inf(λs[k]) - sup(λs[i])),
                abs(sup(λs[k]) - inf(λs[i]))
            )
        end

        sqrt(num/den)
        # den
    end

    Interval.(-θ, θ)
end



include("symtridiagonal.jl")
include("singh2024.jl")

include("hartman2021.jl")


export Singh2024, Hartman2021
export spectral_radius
end
