using OUQBase
using SciMLTesting

run_qa(
    OUQBase;
    api_docs_kwargs = (; docs_src = joinpath(@__DIR__, "..", "..", "..", "docs", "src")),
)
