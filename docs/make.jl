using Documenter
using MixedSubdivisions

makedocs(
    modules = [MixedSubdivisions],
    authors = "Sascha Timme <sascha.timme@gmail.com>",
    sitename = "MixedSubdivisions.jl",
    format = Documenter.HTML(;
        canonical = "https://saschatimme.github.io/MixedSubdivisions.jl",
        edit_link = "master",
        assets = String[],
    ),
    pages = [
        "Home" => "index.md",
    ],
    checkdocs = :exports,
)

deploydocs(
    repo = "github.com/saschatimme/MixedSubdivisions.jl.git",
    devbranch = "master",
    push_preview = true,
)
