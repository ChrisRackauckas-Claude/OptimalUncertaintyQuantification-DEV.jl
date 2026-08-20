using Documenter
using OUQBase, CanonicalMoments, DiscreteMeasures, OUQBenchmarks, OUQDiffEq

include("pages.jl")

makedocs(;
    sitename = "OptimalUncertaintyQuantification.jl",
    authors  = "JuliaHub, AFRL",
    modules  = [OUQBase, CanonicalMoments, DiscreteMeasures, OUQBenchmarks, OUQDiffEq],
    clean    = true,
    doctest  = true,
    checkdocs = :public,
    linkcheck = false,
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", nothing) == "true",
        canonical  = "https://sciml.github.io/OptimalUncertaintyQuantification-DEV.jl/stable/",
    ),
    pages = pages,
)

# Deploy target must be THIS repository: the workflow authenticates with
# GITHUB_TOKEN, which can only push to the repo the workflow runs in (the
# previous juliahub/... target would fail auth).
deploydocs(;
    repo = "github.com/SciML/OptimalUncertaintyQuantification-DEV.jl.git",
    devbranch = "main",
    push_preview = true,
)
