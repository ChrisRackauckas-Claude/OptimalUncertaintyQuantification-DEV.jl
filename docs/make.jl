using Documenter
using OUQBase, CanonicalMoments, DiscreteMeasures, OUQDiffEq

include("pages.jl")

makedocs(;
    sitename = "OptimalUncertaintyQuantification.jl",
    authors  = "JuliaHub, AFRL",
    modules  = [OUQBase, CanonicalMoments, DiscreteMeasures, OUQDiffEq],
    clean    = true,
    doctest  = false,
    linkcheck = false,
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", nothing) == "true",
        canonical  = "https://juliahub.github.io/OptimalUncertaintyQuantification.jl/stable/",
    ),
    pages = pages,
)

deploydocs(;
    repo = "github.com/juliahub/OptimalUncertaintyQuantification.jl.git",
    push_preview = true,
)
