function eigvals(::Hartman2021, A::Symmetric{𝕋}) where {𝕋<:Interval}
    1
end

# Hartman, D., Hladík, M., and Říha, D., “Computing the Spectral Decomposition of Interval Matrices and a Study on Interval Matrix Powers,” Applied Mathematics and Computation, Vol. 403, 2021, p. 126174. https://doi.org/10.1016/j.amc.2021.126174
function eigvecs(
    ::Hartman2021,
    A::SymMatrixUnion{𝕋},
    λ = eigvals(Hartman2021(), A),
    args...;
    kwargs...,
) where {𝕋<:Interval}
    Q = Matrix(similar(A))

    for (k, q) in enumerate(eachcol(Q))
        q .= _hartman_eigenvecs(A, λ[k])
    end
    Q
end

function _hartman_eigenvecs(A, λ, args...; kwargs...)
    B = A - λ*I

    Bc = mid.(B)
    BΔ = radius.(B)

    num = _submatrix_frobenious_norms(BΔ)
    den = _submatrix_frobenious_norms(Bc)

    F = num ./ den

    solved = false
    iters = 0
    while !solved
        idx = Tuple(argmin(F))
        # idx = (3,2)
        _Bc = Bc[1:end .!= idx[1], 1:end .!= idx[2]]
        _Bcstar = Bc[1:end .!= idx[1], idx[2]]

        _BΔ = BΔ[1:end .!= idx[1], 1:end .!= idx[2]]
        _BΔstar = BΔ[1:end .!= idx[1], idx[2]]

        B̃ = _Bc .± _BΔ
        Bstar = _Bcstar .± _BΔstar

        try
            # @show B̃
            x = solve(B̃, -Bstar, args...; kwargs...)
            if all(x .!= Interval(-Inf, Inf)) && all(x .!= ∅)
                insert!(x, idx[2], Interval(1))
                solved = true
                return x
            end
        catch
        end
        F[CartesianIndex(idx)] = Inf
        iters += 1
        if iters >= length(F)
            error("Unable to solve")
        end
    end
    x
end

function _submatrix_frobenious_norms(B)
    ∑ℓ = sum(Base.Fix2(^, 2), B, dims = 2)
    ∑k = sum(Base.Fix2(^, 2), B, dims = 1)
    norm(B)^2 .- ∑ℓ .- ∑k .+ B .^ 2
end
