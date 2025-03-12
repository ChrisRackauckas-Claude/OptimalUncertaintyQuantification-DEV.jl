"""
    simple_real_roots(C, root_solver, args...; kwargs...)

Utility for dispatch of real polynomial root solving for square-free polynomials (i.e, no repeated roots). `args` and `kwargs` are passed to `root_solver`.
This is used for dispatch for AD with respect to the polynomial coefficients.

# Arguments
- `C`: polynomial coefficients, in order of ascending monomial order.
- `root_solver`: function to call for finding the roots
"""
function simple_real_roots(C, root_solver, args...; kwargs...) 
    Real.(root_solver(C, args...; kwargs...))
end

function simple_real_roots(P::AbstractPolynomial, root_solver, args...; kwargs...)
    simple_real_roots(coeffs(P), root_solver, args...; kwargs...)
end


function quadratic_eq_sridhare(coeffs)
    @assert length(coeffs) == 3
    c, b, a = coeffs
    X = similar(coeffs, 2)
    X[1] = (-b - sign(b)*sqrt(b^2 - 4*a*c)) / (2a)
    X[2] = (-b + sign(b)*sqrt(b^2 - 4*a*c)) / (2a)
    X
end

function quadratic_eq_fagnano(coeffs)
    @assert length(coeffs) == 3
    c, b, a = coeffs
    X = similar(coeffs, 2)
    X[1] = 2c / (-b + sign(b)*sqrt(b^2 - 4*a*c))
    X[2] = 2c / (-b - sign(b)*sqrt(b^2 - 4*a*c))
    X
end

function quadratic_eq_fagnano_mod(coeffs)
    @assert length(coeffs) == 3
    c, b, a = coeffs
    X = similar(coeffs, 2)
    X[1] = 2c / (-b*(1 - sqrt(1 - 4*a*c/b^2)))
    X[2] = 2c / (-b*(1 + sqrt(1 - 4*a*c/b^2)))
    X
end

# function tightest_quadratic(coeffs)
#     a, b, c = coeffs
#     x1s, x2s = sridhare(coeffs)
#     x1sv = c/a/x2s
#     x2sv = c/a/x1s

#     x1f, x2f = fagnano(coeffs)
#     x1fv = c/a/x2f
#     x2fv = c/a/x1f

#     x1m, x2m = fagnano_mod(coeffs)
#     x1mv = c/a/x2m
#     x2mv = c/a/x1m

#     x1star = intersect(x1s, x1sv, x1f, x1fv, x1m, x1mv)
#     x2star = intersect(x2s, x2sv, x2f, x2fv, x2m, x2mv)

#     [x1star, x2star]
# end

# function tightest_tm_quadratic(coeffs, p_int)
#     dom = IntervalBox(p_int)
#     Rtm = OUQCanonicalMoments.quadratic_eq_TM(P.coeffs)
#     x1star, x2star = myeval.(Rtm, Ref(dom))
# end

########### Cubic Equations ##############
function _depressed_cubic(coeff::AbstractVector{T}) where T
    d, c, b, a = coeff
    p = (3*a*c - b^2) / (3*a^2)
    q = (2*b^3-9*a*b*c+27*a^2*d) / (27*a^3)
    q, p
end

# Real unique roots only! https://en.wikipedia.org/wiki/Cubic_equation#Trigonometric_solution_for_three_real_roots
function simple_real_cubic_eq(coeff)
    _, _, b, a = coeff
    q, p = _depressed_cubic(coeff)

    map(0:2) do k
        t = 2*sqrt(-p/3)cos(1//3*acos(3*q/(2*p)*sqrt(-3/p)) - 2π*k/3)
        t - b / (3*a)
    end
end

########### Quartic Equations ##############
# function depressed_quartic(coeff::AbstractVector{T}) where T
#     e, d, c, b, a = coeff

#     q, p
# end

# Real unique roots only! 
# https://en.wikipedia.org/wiki/Quartic_function#General_formula_for_roots
# and
# https://en.wikipedia.org/wiki/Quartic_function#Special_cases_of_the_formula
function simple_real_quartic_eq(coeff)
    e, d, c, b, a = coeff
    
    p = (8*a*c - 3b^2) / (8*a^2)
    q = (b^3 - 4a*b*c + 8*a^2*d) / (8*a^3)

    Δ0 = c^2 - 3*b*d + 12*a*e
    Δ1 = 2*c^3 - 9*b*c*d + 27*b^2*e + 27*a*d^2 - 72*a*c*e

    φ = acos(Δ1 / (2*sqrt(Δ0^3)))
    S = 1/2 * sqrt(-2/3*p + 2/(3*a) * sqrt(Δ0) * cos(φ / 3))

    α = -b/(4*a)
    β = sqrt(-4*S^2 - 2p + q/S) / 2
    γ = sqrt(-4*S^2 - 2p - q/S) / 2

    X = similar(coeff, 4)
    X[1] = α + S + γ
    X[2] = α + S - γ
    X[3] = α - S + β
    X[4] = α - S - β
    
    X
end