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
        size_threshold_ignore = ["dev/design/core.md"],
    ),
    checkdocs = :none,
    doctest = true,
    pages = [
        "Home" => "index.md",
        "Getting started" => "getting_started.md",
        "User guide" => [
            "Functions on intervals" => "guide/chebfun.md",
            "ODEs and operators" => "guide/operators.md",
            "Functions on rectangles and boxes" => "guide/multivariate.md",
            "Sphere, disk, and ball" => "guide/geometries.md",
            "Time-dependent PDEs" => "guide/spin.md",
            "The cheb module" => "guide/cheb.md",
            "Plotting" => "guide/plotting.md",
            "Points, quadrature, and transforms" => "guide/utilities.md",
        ],
        "MATLAB differences" => "matlab_differences.md",
        "API reference" => "api.md",
        "Contributor guide" => [
            "Architecture" => "dev/architecture.md",
            "Roadmap" => "dev/roadmap.md",
            "ChebfunCore design proposal" => "dev/design/core.md",
            "Validation" => "dev/validation.md",
            "Porting notes" => "dev/porting_notes.md",
        ],
    ],
)

if github_actions && get(ENV, "GITHUB_REF", "") == "refs/heads/main"
    deploydocs(repo = "github.com/xuanzhaogao/chebfun.jl.git", devbranch = "main")
end
