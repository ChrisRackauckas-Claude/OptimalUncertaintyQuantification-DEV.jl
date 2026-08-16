using SciMLTesting

run_tests(;
    core = joinpath(@__DIR__, "core_tests.jl"),
    qa = (; env = "qa", body = joinpath(@__DIR__, "qa", "qa.jl")),
)
