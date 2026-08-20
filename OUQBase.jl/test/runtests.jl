using SciMLTesting

if get(ENV, "GROUP", "All") == "QA"
    activate_group_env(joinpath(@__DIR__, "qa"))
    include(joinpath(@__DIR__, "qa", "qa.jl"))
else

include("FloodProblem/Q_only.jl")
include("FloodProblem/no_parameters.jl")
include("FloodProblem/construction_matrix.jl")
include("EngagementZones/R_only.jl")

end
