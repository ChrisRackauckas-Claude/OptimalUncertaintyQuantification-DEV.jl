using IntervalEigenSolvers
using Documenter

DocMeta.setdocmeta!(
    IntervalEigenSolvers,
    :DocTestSetup,
    :(using IntervalEigenSolvers);
    recursive = true,
)

makedocs(;
    modules = [IntervalEigenSolvers],
    authors = "TODO",
    sitename = "IntervalEigenSolvers.jl",
    format = Documenter.HTML(;),
    pages = ["Home" => "index.md"],
)
