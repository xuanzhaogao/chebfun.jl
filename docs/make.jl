using Chebfun
using Documenter

github_actions = get(ENV, "GITHUB_ACTIONS", "") == "true"

makedocs(
    sitename = "Chebfun.jl",
    modules = [
        Chebfun, Chebfun.cheb, Chebfun.ChebfunCore, Chebfun.Chebfun1D,
        Chebfun.ChebfunOperators, Chebfun.ChebfunMultivariate, Chebfun.ChebfunGeometries,
        Chebfun.ChebfunSpin,
    ],
    remotes = nothing,
    format = Documenter.HTML(
        prettyurls = github_actions,
        repolink = "https://github.com/xuanzhaogao/chebfun.jl",
        edit_link = "main",
        size_threshold_warn = 180 * 1024,
        size_threshold_ignore = ["dev/design/core.md", "dev/design/simplify.md"],
    ),
    checkdocs = :none,
    doctest = true,
    pages = [
        "Home" => "index.md",
        "Method" => "method.md",
        "Usage" => "usage.md",
        "Examples" => "examples.md",
        "Accuracy and cost" => "accuracy.md",
        "MATLAB differences" => "matlab_differences.md",
        "API" => [
            "api.md",
            "Core" => "api/core.md",
            "Functions on intervals" => "api/intervals.md",
            "Operators" => "api/operators.md",
            "Functions in 2D and 3D" => "api/multivariate.md",
            "Sphere, disk, and ball" => "api/geometries.md",
            "Time-dependent PDEs" => "api/spin.md",
            "Umbrella" => "api/cheb.md",
        ],
        "Developer notes" => [
            "Architecture" => "dev/architecture.md",
            "Roadmap" => "dev/roadmap.md",
            "ChebfunCore design proposal" => "dev/design/core.md",
            "Architecture simplification" => "dev/design/simplify.md",
            "Validation" => "dev/validation.md",
            "Porting notes" => "dev/porting_notes.md",
        ],
    ],
)

if github_actions && get(ENV, "GITHUB_REF", "") == "refs/heads/main"
    deploydocs(repo = "github.com/xuanzhaogao/chebfun.jl.git", devbranch = "main")
end
