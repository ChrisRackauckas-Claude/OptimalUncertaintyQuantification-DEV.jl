using SciMLTesting

if get(ENV, "GROUP", "All") == "QA"
    activate_group_env(joinpath(@__DIR__, "qa"))
    include(joinpath(@__DIR__, "qa", "qa.jl"))
else

include("slotine_ode_in_loop.jl")
include("slotine_reachability.jl")
include("mixed_initial_conditions.jl")

end
