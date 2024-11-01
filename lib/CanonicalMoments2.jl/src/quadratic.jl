mysign(b) = sign(b)
# mysign(b::TaylorModelN) = -1

function sridhare(a,b,c)
    x1 = (-b - mysign(b)*sqrt(b^2 - 4*a*c)) / 2a
    x2 = (-b + mysign(b)*sqrt(b^2 - 4*a*c)) / 2a
    [x1, x2]
end

function fagnano(a,b,c)
    x1 = 2c / (-b + mysign(b)*sqrt(b^2 - 4*a*c))
    x2 = 2c / (-b - mysign(b)*sqrt(b^2 - 4*a*c))
    [x1, x2]
end

function fagnano_mod(a,b,c)
    x1 = 2c / (-b*(1 - sqrt(1 - 4*a*c/b^2)))
    x2 = 2c / (-b*(1 + sqrt(1 - 4*a*c/b^2)))
    [x1, x2]
end

function tightest_quadratic(coeffs)
    a,b,c = coeffs
    x1s, x2s = sridhare(a,b,c)
    x1sv = c/a/x2s
    x2sv = c/a/x1s

    x1f, x2f = fagnano(a,b,c)
    x1fv = c/a/x2f
    x2fv = c/a/x1f

    x1m, x2m = fagnano_mod(a,b,c)
    x1mv = c/a/x2m
    x2mv = c/a/x1m

    x1star = intersect(x1s, x1sv, x1f, x1fv, x1m, x1mv)
    x2star = intersect(x2s, x2sv, x2f, x2fv, x2m, x2mv)

    [x1star, x2star]
end

# function tightest_tm_quadratic(coeffs, p_int)
#     dom = IntervalBox(p_int)
#     Rtm = OUQCanonicalMoments.quadratic_eq_TM(P.coeffs)
#     x1star, x2star = myeval.(Rtm, Ref(dom))
# end