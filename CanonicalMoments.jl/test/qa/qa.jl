using CanonicalMoments
using SciMLTesting

run_qa(
    CanonicalMoments;
    api_docs_kwargs = (; docs_src = joinpath(@__DIR__, "..", "..", "..", "docs", "src")),
    reexports_allow = (
        :DiscreteMeasure,
        :ProductDiscreteMeasure,
        :expectation,
        :clamp_domain,
        :clamp_weight,
        :support,
        :weights,
        :marginals,
        :order,
        :denominator,
        :numerator,
    ),
)
