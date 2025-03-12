module CanonicalMoments

using Polynomials, LinearAlgebra, RecurrenceRelationships, Reexport

@reexport using DiscreteMeasures

import Base: isapprox, inv, denominator, numerator
import Statistics: mean
import LinearAlgebra: issymmetric
import DiscreteMeasures: support, weights
import Polynomials: denominator, numerator

const DEFAULT_ROOT_SOLVER(C, args...; kwargs...) = Polynomials.roots(Polynomial(C), args...; kwargs...)
const DEFAULT_EIGENVAL_SOLVER = LinearAlgebra.eigvals
const DEFAULT_EIGENVEC_SOLVER = LinearAlgebra.eigvecs
const DEFAULT_LINEARSOLVE_SOLVER = \

include("utils.jl")

include("orthopoly_roots.jl")
export quadratic_eq_sridhare, quadratic_eq_fagnano, quadratic_eq_fagnano_mod, simple_real_cubic_eq

include("moment_sequences.jl")
export RawMomentSequence, CentralMomentSequence, UnitIntervalRawMomentSequence, CanonicalMomentSequence
export moments, order, lbound, ubound

include("moment_conversion.jl")

include("stieltjes.jl")
export StieltjesTransform, denominator, numerator

include("measure_transform_algs.jl")
export PolyRootsSupportAlg, EigvalSupportAlg
export LinearSolveWeightAlg, PolyWeightAlg, EigvecWeightAlg

include("measure_transforms.jl")
export DiscreteMeasureTransform1

end # module CanonicalMoments
