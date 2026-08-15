using CanonicalMoments
using SciMLTesting

run_qa(
    CanonicalMoments;
    api_docs_kwargs = (; docs_src = joinpath(@__DIR__, "..", "..", "..", "docs", "src")),
)
