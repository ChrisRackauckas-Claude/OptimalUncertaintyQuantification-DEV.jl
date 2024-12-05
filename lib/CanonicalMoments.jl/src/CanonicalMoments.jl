module CanonicalMoments

using Polynomials
using PolynomialRoots
using TaylorSeries, TaylorModels

const TM_TYPES = Union{TaylorModel1, TaylorModelN}

include("quadratic.jl")
include("IntervalArithmeticExt.jl")

# MODIFIED VERSION OF PolynomialRoots.jl
# TODO: IMPROVE USING INTERVAL SPECIFIC METHOD. 
quadratic_eq(poly::Polynomial) = quadratic_eq(coeffs(poly))
function quadratic_eq(poly::AbstractVector) 
    c, b, a = poly
    Δ = sqrt(b^2 - 4//1*a*c)
    if real(conj(b)*Δ) >= 0
        x0 = -1//2*(b + Δ)
    else
        x0 = -1//2*(b - Δ)
    end
    if x0 == 0
        x1 = x0
    else
        x1 = c / x0 # Viete's formula
        x0 = x0 / a
    end
    return [x0, x1]
end

quadratic_eq(p::AbstractVector{<:TM_TYPES}) = quadratic_eq_TM(p)

function quadratic_eq_TM(poly::AbstractVector) 
    c, b, a = poly
    Δ = sqrt(b^2 - 4//1*a*c)
    # if real(conj(b)*Δ) >= 0
    # if b*Δ >= 0
        x0 = -1//2*(b + Δ)
    # else
        # x0 = -1//2*(b - Δ)
    # end
    if x0 == 0
        x1 = x0
    else
        x1 = c / x0 # Viete's formula
        x0 = x0 / a
    end
    return [x0, x1]
end

# MODIFIED VERSION OF PolynomialRoots.jl
# TODO: IMPROVE USING INTERVAL SPECIFIC METHOD. 
cubic_eq(poly::Polynomial) = cubic_eq(coeffs(poly))
function cubic_eq(poly::AbstractVector{T}) where T
    # Cubic equation solver for complex polynomial (degree=3)
    # http://en.wikipedia.org/wiki/Cubic_function   Lagrange's method
    half = 1//2
    third = 1//3
    a1  =  1 / poly[4]
    E1  = -poly[3]*a1
    E2  =  poly[2]*a1
    E3  = -poly[1]*a1
    s0  =  E1
    E12 =  E1^2
    A   =  2*E1*E12 - 9*E1*E2 + 27*E3 # = s1^3 + s2^3
    B   =  E12 - 3*E2                 # = s1 s2
    # quadratic equation: z^2 - Az + B^3=0  where roots are equal to s1^3 and s2^3
    Δ = sqrt(A^2 - 4*B^3)
    if real(conj(A)*Δ)>=0 # scalar product to decide the sign yielding bigger magnitude
        s1 = exp(log(half * (A + Δ)) * third)
    else
        s1 = exp(log(half * (A - Δ)) * third)
    end
    if s1 == 0
        s2 = s1
    else
        s2 = B / s1
    end
    
    zeta1 = complex(-half, sqrt(real(T(3)))*half)  # replaces # zeta1 = complex(-0.5, sqrt(3.0)*0.5) to make rigorous
    zeta2 = conj(zeta1)
    return [third*(s0 + s1 + s2), third*(s0 + s1*zeta2 + s2*zeta1), third*(s0 + s1*zeta1 + s2*zeta2)]
end

cubic_eq(p::AbstractVector{<:TM_TYPES}) = cubic_eq_TM(p)

function cubic_eq_TM(poly::AbstractVector{T}) where T
    # Cubic equation solver for complex polynomial (degree=3)
    # http://en.wikipedia.org/wiki/Cubic_function   Lagrange's method
    half = 1//2
    third = 1//3
    a1  =  1 / poly[4]
    E1  = -poly[3]*a1
    E2  =  poly[2]*a1
    E3  = -poly[1]*a1
    s0  =  E1
    E12 =  E1^2
    A   =  2*E1*E12 - 9*E1*E2 + 27*E3 # = s1^3 + s2^3
    B   =  E12 - 3*E2                 # = s1 s2
    # quadratic equation: z^2 - Az + B^3=0  where roots are equal to s1^3 and s2^3
    Δ = sqrt(A^2 - 4*B^3)
    if real(conj(A)*Δ)>=0 # scalar product to decide the sign yielding bigger magnitude
        s1 = exp(log(half * (A + Δ)) * third)
    else
        s1 = exp(log(half * (A - Δ)) * third)
    end
    if s1 == 0
        s2 = s1
    else
        s2 = B / s1
    end
    
    zeta1 = complex(-half, sqrt(real(T(3)))*half)  # replaces # zeta1 = complex(-0.5, sqrt(3.0)*0.5) to make rigorous
    zeta2 = conj(zeta1)
    return [third*(s0 + s1 + s2), third*(s0 + s1*zeta2 + s2*zeta1), third*(s0 + s1*zeta1 + s2*zeta2)]
end

function poly_roots(P::Polynomial, lb, ub)
    _coeffs = Complex.(coeffs(P))

    if degree(P) == 2
        x = real.(quadratic_eq(_coeffs))
    elseif degree(P) == 3
        x = real.(cubic_eq(_coeffs))
    else
        x = poly_roots(_coeffs, lb, ub)
    end
end

function poly_roots(coeffs::AbstractVector, lb, ub)
    x = PolynomialRoots.roots(coeffs)
    
    @assert all(abs.(imag.(x)) .< 1e-6)
    # filter(x-> lb ≤ x ≤ ub, real.(x))
    real(x)
end

function p2(c1, c2)
    return (c2 - c1^2) / (c1 * (1 - c1))
end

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

function norm_moments(li, ui, ci)
    return map(1:length(ci)) do j
        s = mapreduce(+, 1:j) do k
            binomial(j, k) * (-li)^(j - k) * ci[k]
        end
        (s + (-li)^j) / (ui - li)^j
    end
end

function moments_to_canonical(l, u, c, p_free)
    c̃ = norm_moments(l, u, c)
    N = length(c̃)
    if N == 1
        p_fixed = c̃[1] + 0*p_free[1] #0 * p needed to support TM to get correct type
    elseif N == 2
        p_fixed = [c̃[1], p2(c̃...)] .+ 0*p_free[1] # needed for TM
    else
        p_fixed = QD_algorithm(c̃)  # TODO add TM support
    end
    p = vcat(p_fixed, p_free)
    return p
end

base_length(p) = Int(floor((length(p) - 1) / 2))

function make_poly(l, u, p::Vector{T}) where T
    N = base_length(p)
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

make_poly(l, u, p::Vector{<:TM_TYPES}) = make_poly_TM(l,u,p)
function make_poly_TM(l, u, p::Vector{T}) where T
    N = base_length(p)
    ζ_ = ζ(p)
    TS = Taylor1(N+1)
    P = fill(p[1]*0.0 + 0*TS, N+2)
    P[1] =  0*p[1]+1 + 0*TS
    coeffs = fill(0*p[1], N+2)
    coeffs[1] = -l - (u - l) * ζ_[1]
    coeffs[2] = 0*p[1] + 1
    P[2] = Taylor1(coeffs)
    for k in 1:N
        ak = -ζ_[2*k-1] * ζ_[2*k] * (u - l)^2
        coeffs = fill(0*p[1], N+2)
        coeffs[1] = -l - (ζ_[2*k] + ζ_[2*k+1]) * (u - l)
        coeffs[2] = 0*p[1] + 1
        bk = Taylor1(coeffs)
        P[k+2] = bk * P[k+1] + ak * P[k]
    end
    P[end]
end

function domain_restrict(roots::AbstractVector, lb, ub)
    filter(r->  lb - 10eps() ≤ r ≤ ub + 10eps(), roots)  # TODO how to deal w/ optimizer evaluating just outside domain?
end

function canonical_to_position(l, u, p::Vector{T}) where T
    P = make_poly(l, u, p)
    x = poly_roots(P, l, u)
    # intersect.(Interval(l,u), x)
    # domain_restrict(x, l, u)
end

function weight_restrict(w::T) where T
    if w < 0
        zero(T)
    elseif w > 1
        one(T)
    else
        w
    end
end

function make_linear_system(x, c)
    N = length(c)
    # @show N
    As = vcat(transpose([x.^j for j in 1:N])...)
    # @show As
    A = vcat(ones(N + 1)', As)
    b = vcat(1, c)
    return A, b
end

function position_to_weight(x, c)
    A, b = make_linear_system(x, c)
    x = A\b
    weight_restrict.(x)
end

function pof(ql, qu, c, g, p_free; raw=true)
    # restrict to just 1st and 2nd raw moments:
    #   p_1 = c_1,     p_2 = (c_2 - c_1^2) / (c_1 (1 - c_1))
    # 2nd raw moment from standard deviation and mean:
    #   c_2 = σ^2 + μ^2

    if !raw
        # TODO: transform into raw moments
    end
        
    d = length(ql)
    P = moments_to_canonical.(ql, qu, c, p_free)
    X = canonical_to_position.(ql, qu, P)
    Ω = position_to_weight.(X, c)
    return combinatorial_sum(g, X, Ω)
end

expectation = pof

function _tensor(X)
    ranges = [1:length(Xi) for Xi in X]
    index_combinations = Iterators.product(ranges...)
    loc =  map(index_combinations) do inds
        Xi = getindex.(X, inds)
        # prod(getindex.(ω, inds)) * g(getindex.(X, inds))
    end
    vec(reshape(loc, :, 1))
end

function _tensorweights(X, Ω)
    ranges = [1:length(Xi) for Xi in X]
    index_combinations = Iterators.product(ranges...)
    weights =  map(index_combinations) do inds
        prod(getindex.(Ω, inds))
    end
    vec(reshape(weights, :, 1))
end



function measure(ql, qu, c, p_free; tol = nothing)
    P = moments_to_canonical.(ql, qu, c, p_free)
    X = canonical_to_position.(ql, qu, P)
    Ω = position_to_weight.(X, c)
    @show X
    ranges = [1:length(Xi) for Xi in X]
    index_combinations = Iterators.product(ranges...)
    # loc =  map(index_combinations) do inds
    #     Xi = getindex.(X, inds)
    #     # prod(getindex.(ω, inds)) * g(getindex.(X, inds))
    # end
    # loc = vec(reshape(loc, :, 1))
    loc = _tensor(X)


    # weights =  map(index_combinations) do inds
    #     prod(getindex.(Ω, inds))
    # end
    # weights = vec(reshape(weights, :, 1))
    weights = _tensorweights(X, Ω)

    if !isnothing(tol)
        z = filter(z -> z[2] > tol, collect(zip(loc, weights)))
        loc = getindex.(z, 1)
        weights = getindex.(z, 2)
    end

    (x = loc, weight = weights, ind_weights = Ω)
end

function _weights_frac(x, c)
    A, b = CanonicalMoments.make_linear_system(x, c)
    # w1 = (b[2] - A[2,1]) / (A[2,2] - A[2,1])
    # w2 = 1 - w1
    # [w1, w2]
    num = (b[2] - A[2,1])
    den = A[2,2] - A[2,1]
    num, den
end

function myeval(tm, a)
    Δ = remainder(tm)
    return tm.pol(a) + Δ
end

function moment_transform(ql, qu, c; order = 5)
    
    lb = Interval.(ql); ub = Interval.(qu)

    free = Interval(0,1)
    p_int = map(1:length(c)) do i
        fill(free, length(c[i]) + 1)
    end

    c_int = map(c) do _c
        Interval.(_c)
    end

    _p = vcat(p_int...)
    dom = IntervalBox(_p)
    x0 = IntervalBox(mid(dom))
    set_variables("p"; numvars=length(dom), order=2*order)
    
    idx = 0
    p_TM = map(1:length(p_int)) do i
        map(1:length(p_int[i])) do j
            idx+=1
            TaylorModelN(idx, order, x0, dom)
        end
    end

    can_tm = moments_to_canonical.(lb, ub, c_int, p_TM)
    P = CanonicalMoments.make_poly.(lb, ub, can_tm)
    coeffs = getfield.(P, :coeffs)
    Rtm = CanonicalMoments.quadratic_eq.(coeffs)
    ex = diam.(dom)/2
    ev = Interval.(-ex, ex)

    Rtm = myeval.(Rtm, Ref(dom))
    


    # @assert all(length.(c) .== 1)
    # nd = _weights_frac.(R, c_int)
end

function combinatorial_sum(g, X, ω)
    ranges = [1:length(Xi) for Xi in X]
    index_combinations = Iterators.product(ranges...)
    return mapreduce(+, index_combinations) do inds
        ωi = getindex.(ω, inds)
        Xi = getindex.(X, inds)
        prod(getindex.(ω, inds)) * g(getindex.(X, inds))
    end
end

export pof, expectation, moment_transform, measure, tightest_quadratic


end # module CanonicalMoments
