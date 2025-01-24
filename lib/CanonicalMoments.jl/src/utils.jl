isvalidbounds(lb, ub) = ifelse(lb < ub, true, false)

"""
    _real_square_free_roots(C, root_solver, args...; kwargs...)

Utility for dispatch of real polynomial root solving for square-free polynomials (i.e, no repeated roots). `args` and `kwargs` are passed to `root_solver`.
This is used for dispatch for AD with respect to the polynomial coefficients.

# Arguments
- `C`: polynomial coefficients, in order of ascending monomial order.
- `root_solver`: function to call for finding the roots
"""
function _real_square_free_roots(C, root_solver, args...; kwargs...) 
    Real.(root_solver(C, args...; kwargs...))
end

function _real_square_free_roots(P::AbstractPolynomial, root_solver, args...; kwargs...)
    _real_square_free_roots(coeffs(P), root_solver, args...; kwargs...)
end