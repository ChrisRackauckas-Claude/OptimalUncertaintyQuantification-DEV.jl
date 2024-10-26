module OptimalUncertaintyQuantification

export dev_subpkg, activate_subpkg_env
include("pkg_utils.jl")

dev_subpkg("SpatialBranchAndBound.jl")
dev_subpkg("CanonicalMoments.jl")

using Pkg
Pkg.instantiate()

using Reexport

@reexport using CanonicalMoments
@reexport using SpatialBranchAndBound

end # module