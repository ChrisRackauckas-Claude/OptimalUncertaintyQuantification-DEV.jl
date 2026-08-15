using OUQDiffEq
using SciMLTesting

run_qa(
    OUQDiffEq;
    api_docs_kwargs = (; docs_src = joinpath(@__DIR__, "..", "..", "..", "docs", "src")),
)
