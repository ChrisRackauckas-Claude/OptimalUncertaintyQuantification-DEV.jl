mysign(b) = sign(b)
# mysign(b::TaylorModelN) = -1

function quadratic_eq_sridhare(coeffs)
    @assert length(coeffs) == 3
    c, b, a = coeffs
    X = similar(coeffs, 2)
    X[1] = (-b - mysign(b)*sqrt(b^2 - 4*a*c)) / (2a)
    X[2] = (-b + mysign(b)*sqrt(b^2 - 4*a*c)) / (2a)
    X
end

function quadratic_eq_fagnano(coeffs)
    @assert length(coeffs) == 3
    c, b, a = coeffs
    X = similar(coeffs, 2)
    X[1] = 2c / (-b + mysign(b)*sqrt(b^2 - 4*a*c))
    X[2] = 2c / (-b - mysign(b)*sqrt(b^2 - 4*a*c))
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