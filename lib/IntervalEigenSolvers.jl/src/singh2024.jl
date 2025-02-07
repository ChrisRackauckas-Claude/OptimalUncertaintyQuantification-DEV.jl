# [1]  Singh, S., and Panda, G., “SVD Enclosure of a Class of Interval Matrices,” Information Sciences, Vol. 666, 2024, p. 120386. https://doi.org/10.1016/j.ins.2024.120386

function isregular(A::SymMatrixUnion{𝕋}) where {𝕋 <: Interval}
    ΔA = radius.(A)
    Ainf = inf.(A)
    Asup = sup.(A)
    
    α = 2 / (opnorm(Ainf, 1) + 2*(opnorm(ΔA, 1) + 1))
    Cstar = max.(abs.(I + α*Ainf), abs.(I + α*Asup))
    
    spectral_radius(Cstar) < 1 ? true : false
end

# thm 3.3
function isregular(A::SymMatrixUnion{𝕋}, a) where {𝕋 <: Interval}
    N = maximum(size(A))

    K = A - a*I
    Kc = mid.(K)
    ΔK = radius.(K)
    KcTKc = transpose(Kc)*Kc
    
    # condition a
    # if isposdef(KcTKc - opnorm(ΔK, 2)*I) 
    #     println("cond a")
    #     return true
    # end

    # condition d
    # if isregular(K)
    #     ##println("cond b")
    #     return true
    # end

    if rank(Kc) == N 
        ΔKTΔK = transpose(ΔK)*ΔK

        #condition b & condition c2
        # B = abs.(inv(KcTKc)) * ΔKTΔK
        # if spectral_radius(B) < 1
        # #    println("cond c2")
        #     return true
        # end

        #condition c1
        B = abs.(inv(Kc)) * ΔK
        if spectral_radius(B) < 1
            # println("cond c1")
            return true
        end

        #condition c3
        # _, SΔ, _ = svd(ΔK)
        # _, SKc, _= svd(Kc)
        # if maximum(SΔ) / minimum(SKc) < 1
            ## println("cond c3")
        #     return true
        # end
    end

    return false
end

function eigvals(::Singh2024, A::SymMatrixUnion{𝕋}; α0 = 0.99, ζ = 0.5, kwargs...) where {𝕋 <: Interval}
    @assert 0 < ζ < 1
    @assert α0 > 0

    Ac = mid.(A)
    ΔA = radius.(A)

    λc = eigvals(Ac)
    ρ = spectral_radius(ΔA)

    map(λc) do λ
        _sym_eigvals(A, λ, ρ, α0, ζ; kwargs...)
    end
    
end

function _sym_eigvals(A, λc, ρ, α0, ζ; maxiters = 500)
    λ_inf = λc - ρ
    λ_sup = λc + ρ

    μ = NaN
    η = NaN

    α = α0 
    p=0
    step0 = 0
    while isnan(μ) 
        
        # step = α
        step = (1-α)*(λc - λ_inf)
        # @show λ_inf, λ_sup, step
        if isregular(A, λ_inf + Interval(0, step))
            λ_inf = λ_inf + step
            step0 = step
        else
            μ = λ_inf - step0
        end
        p = p + 1
        # @show p
        if p == maxiters
            error("Iteration limit exceeded")
        end
        # α = ζ * α
    end

    α = α0
    p=0
    step0 = 0
    while isnan(η)
        
        step = (1-α)*(λ_sup - λc)
        # @show λ_inf, λ_sup, step
        if isregular(A, λ_sup - Interval(step, 0))
            λ_sup = λ_sup - step
            step0 = step
        else
            # @show step0
            η = λ_sup + step0
        end

        p = p + 1
        # @show p
        if p == maxiters
            error("Iteration limit exceeded")
        end
        
        # α = ζ * α
    end

    Interval(μ, η)
end


function eigvecs(::Singh2024, A::SymMatrixUnion{𝕋}, λ = eigvals(Singh2024(), A)) where {𝕋 <: Interval}
    Q = Matrix(similar(A))

    for (k, q) in enumerate(eachcol(Q))
        # @show k
        q .= _singh_eigenvecs(A, λ[k])
    end

    Q
end

function _singh_eigenvecs(A, λ)
    D = A - λ*I
    N = size(A)[1]
    # display( D)
    ρs = map(1:N) do j
        Dj = D[:, 1:end .!= j]
        Dcj = mid.(Dj)
        if rank(Dcj) > N - 1
            return Inf
        end
        spectral_radius(abs.(pinv(Dcj)) * radius.(Dj))
        # spectral_radius(pinv(abs.(Dcj)) * radius.(Dj))
    end

    # @show ρs
    j = argmin(ρs)
    # @show ρs[j]
    @assert ρs[j] < 1
    # Dj = D[:, 1:end .!= j]
    # dj = D[:, j]
    Dj, dj = _pull_column(D, j)
    Dcj = mid.(Dj)

    # display(pinv(Dcj)*Dj)
    # display(-pinv(Dcj)*dj)
    z = solve(pinv(Dcj)*Dj, -pinv(Dcj)*dj, HansenBliekRohn())

    insert!(z, j, interval(1))
    z
end

