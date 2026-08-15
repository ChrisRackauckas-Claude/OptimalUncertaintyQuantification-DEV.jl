using OUQBenchmarks
using SciMLTesting

run_qa(
    OUQBenchmarks;
    api_docs_kwargs = (; docs_src = joinpath(@__DIR__, "..", "..", "..", "docs", "src")),
)
