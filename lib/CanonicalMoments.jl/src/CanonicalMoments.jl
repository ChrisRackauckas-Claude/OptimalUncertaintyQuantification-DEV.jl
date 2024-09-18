module CanonicalMoments

using Polynomials, PolynomialRoots

# MODIFIED VERSION OF PolynomialRoots.jl
# TODO: IMPROVE USING INTERVAL SPECIFIC METHOD. 
quadratic_eq(poly::Polynomial) = quadratic_eq(coeffs(poly))
function quadratic_eq(poly::AbstractVector) 
    c, b, a = poly
    Δ = sqrt(b*b - 4//1*a*c)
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
    E12 =  E1*E1
    A   =  2*E1*E12 - 9*E1*E2 + 27*E3 # = s1^3 + s2^3
    B   =  E12 - 3*E2                 # = s1 s2
    # quadratic equation: z^2 - Az + B^3=0  where roots are equal to s1^3 and s2^3
    Δ = sqrt(A*A - 4*B*B*B)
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
        p_fixed = c̃[1]
    elseif N == 2
        p_fixed = [c̃[1], p2(c̃...)]
    else
        p_fixed = QD_algorithm(c̃)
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

function domain_restrict(roots::AbstractVector, lb, ub)
    filter(r->  lb ≤ r ≤ ub, roots)
end

function canonical_to_position(l, u, p::Vector{T}) where T
    P = make_poly(l, u, p)
    x = poly_roots(P, l, u)
    domain_restrict(x, l, u)
end

function make_linear_system(x, c)
    N = length(c)
    As = vcat([x.^j for j in 1:N]'...)
    A = vcat(ones(N + 1)', As)
    b = vcat(1, c)
    return A, b
end

function position_to_weight(x, c)
    A, b = make_linear_system(x, c)
    A\b
end


"""
    expectation(ql, qu, c, g, p_free)

`ql::Vector`: lower bounds for each dimension 
`qu::Vector`: upper bounds for each dimension
`c::Vector{Vector}`: Raw moments constraints, `e.g. c[i]::Vector` is the vector of moments constraints for dimension `i`
`g`: Function to compute expectation of
`p::Vector{Vector}`: Position in the canonical moments space. `e.g. p[i]::Vector` is the position for dimension `i`. Note `length(p[i]) == length(c[i]) + 1` 
"""
function expectation(ql, qu, c, g, p_free)
    P = moments_to_canonical.(ql, qu, c, p_free)
    X = canonical_to_position.(ql, qu, P)
    Ω = position_to_weight.(X, c)
    combinatorial_sum(g, X, Ω)
end

# OUQ linear combination
function combinatorial_sum(g, X, ω)
    ranges = [1:length(Xi) for Xi in X]
    index_combinations = Iterators.product(ranges...)
    return mapreduce(+, index_combinations) do inds
        ωi = getindex.(ω, inds)
        Xi = getindex.(X, inds)
        prod(getindex.(ω, inds)) * g(getindex.(X, inds))
    end
end

export expectation

end # module CanonicalMoments
