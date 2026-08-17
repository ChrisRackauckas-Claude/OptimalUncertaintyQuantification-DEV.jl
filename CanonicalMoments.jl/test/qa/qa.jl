using CanonicalMoments
using SciMLTesting

run_qa(
    CanonicalMoments;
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
