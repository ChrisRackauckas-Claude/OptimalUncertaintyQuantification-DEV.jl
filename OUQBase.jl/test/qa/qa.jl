using OUQBase
using SciMLTesting

run_qa(
    OUQBase;
    api_docs_kwargs = (; docs_src = joinpath(@__DIR__, "..", "..", "..", "docs", "src")),
    ei_kwargs = (
        all_qualified_accesses_are_public = (;
            ignore = (
                :default_is_atomic,
                :default_substitute_filter,
                :evaluate,
                :geq,
                :isbinop,
                :leq,
            ),
        ),
        all_explicit_imports_are_public = (; ignore = (:Operator,)),
    ),
    reexports_allow = (
        :EigvalSupportAlg,
        :EigvecWeightAlg,
        :PolyRootsSupportAlg,
        :PolyWeightAlg,
    ),
)
