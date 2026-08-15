using DiscreteMeasures
using SciMLTesting

run_qa(
    DiscreteMeasures;
    api_docs_kwargs = (; docs_src = joinpath(@__DIR__, "..", "..", "..", "docs", "src")),
)
