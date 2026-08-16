module CanonicalMoments

import DiscreteMeasures
import DiscreteMeasures: order, support, weights
using DiscreteMeasures: DiscreteMeasure, ProductDiscreteMeasure,
    expectation, clamp_domain, clamp_weight, support, weights, marginals, order
import LinearAlgebra
import LinearAlgebra: issymmetric
using LinearAlgebra: SymTridiagonal
import Polynomials
using Polynomials: AbstractPolynomial, Polynomial, coeffs
import RecurrenceRelationships
using RecurrenceRelationships: forwardrecurrence
using Reexport: @reexport

# These measure operations are part of CanonicalMoments' documented convenience
# API; the explicit list prevents unrelated DiscreteMeasures exports from
# becoming public here.
@reexport using DiscreteMeasures: DiscreteMeasure, ProductDiscreteMeasure,
    expectation, clamp_domain, clamp_weight, support, weights, marginals, order

import Base: isapprox, denominator, numerator
import Statistics: mean

function DEFAULT_ROOT_SOLVER(C, args...; kwargs...)
    return if length(C) == 3      # 2nd order
        quadratic_eq_sridhare(C, args...; kwargs...)
    elseif length(C) == 4  # 3rd order
        simple_real_cubic_eq(C, args...; kwargs...)
    elseif length(C) == 5  # 4th order
        simple_real_quartic_eq(C, args...; kwargs...)
    else
        Polynomials.roots(Polynomial(C), args...; kwargs...)
    end
end
const DEFAULT_EIGENVAL_SOLVER = LinearAlgebra.eigvals
const DEFAULT_EIGENVEC_SOLVER = LinearAlgebra.eigvecs
const DEFAULT_LINEARSOLVE_SOLVER = \

include("utils.jl")

include("orthopoly_roots.jl")
export quadratic_eq_sridhare,
    quadratic_eq_fagnano,
    quadratic_eq_fagnano_mod,
    simple_real_cubic_eq,
    simple_real_quartic_eq

include("moment_sequences.jl")
export RawMomentSequence,
    CentralMomentSequence, UnitIntervalRawMomentSequence, CanonicalMomentSequence
export moments, order, lbound, ubound

include("moment_conversion.jl")

include("stieltjes.jl")
export StieltjesTransform, denominator, numerator

include("measure_transform_algs.jl")
export PolyRootsSupportAlg, EigvalSupportAlg
export LinearSolveWeightAlg, PolyWeightAlg, EigvecWeightAlg
public AbstractSupportAlg, AbstractWeightAlg

include("measure_transforms.jl")
export DiscreteMeasureTransform1

end # module CanonicalMoments
