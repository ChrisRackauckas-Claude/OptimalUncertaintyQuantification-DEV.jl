# [1]  Hladík, M., “Eigenvalues of Symmetric Tridiagonal Interval Matrices Revisited.” https://doi.org/10.48550/arXiv.1704.03670

function eigvals(A::SymTridiagonal{𝕋}) where {𝕋 <: Interval}
    ub = _eigvals_ubound(A) 
    lb = -_eigvals_ubound(-A) |> reverse
    interval.(lb, ub)
end

function _eigvals_ubound(A)
    α = max(-minimum(inf.(diag(A))), 0)
    a = diag(A) .+ α
    b = map(diag(A, 1)) do bi
        if inf(bi) ≥ 0
            bi
        elseif sup(bi) ≤ 0
            -bi
        else
            map(0, -inf(bi), sup(bi))
        end
    end

    Â = SymTridiagonal(a, b)
    # display(Â)

    Ac = mid.(Â)

    vals, vecs = eigen(Ac)

    map(enumerate(vals), eachcol(vecs)) do (k, λ), x
        Δ = sign_changes(x)
        if sum(Δ) == 0
            eigvals(sup.(Â))[k]
        else
            0
            _a = sup.(a)
            _b = map(b, Δ) do bi, Δi
                Δi ? inf(bi) : sup(bi)
            end
            _A = SymTridiagonal(_a, _b)
            # display(_A)
            eigvals(_A)[k]
        end
    end .- α
end

function sign_changes(v::AbstractVector)
    # c = 0
    # for i ∈ firstindex(v):lastindex(v)-1
    #     c += sign(v[i]) != sign(v[i+1])
    # end
    # c

    map(firstindex(v):lastindex(v)-1) do i
        sign(v[i]) != sign(v[i+1])
    end
end