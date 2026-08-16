using ADTypes
using OUQBase
using Test

@test OUQBase.AbstractADType === ADTypes.AbstractADType

include("FloodProblem/Q_only.jl")
include("FloodProblem/no_parameters.jl")
include("FloodProblem/construction_matrix.jl")
include("EngagementZones/R_only.jl")
