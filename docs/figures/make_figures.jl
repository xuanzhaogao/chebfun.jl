# From the repository root:
# julia --project=docs docs/figures/make_figures.jl
using Chebfun, CairoMakie
using CSV, Markdown

const SOURCE_DIR = normpath(joinpath(@__DIR__, "..", "src"))
const ASSET_DIR = joinpath(SOURCE_DIR, "assets")

function save_figure(name, fig; svg=false)
    save(joinpath(ASSET_DIR, name * ".png"), fig; px_per_unit=1.5)
    svg && save(joinpath(ASSET_DIR, name * ".svg"), fig)
    @info "Saved figure" name
end

# Run the same code that readers see on the page, in a fresh module for
# each example so a snippet cannot depend on names from another snippet.
function render_example(page, title)
    blocks = Markdown.parse_file(joinpath(SOURCE_DIR, page)).content
    start = findfirst(block -> block isa Markdown.Header{2} && block.text == [title], blocks)
    isnothing(start) && error("Missing heading '$title' in $page")
    stop = findnext(block -> block isa Markdown.Header{2}, blocks, start + 1)
    section = blocks[start + 1:something(stop, length(blocks) + 1) - 1]
    code = only(block.code for block in section if block isa Markdown.Code && block.language == "julia")
    return Base.include_string(Module(gensym(:ChebfunExample)), code, "$page ($title)")
end

function genoa_ratios()
    modes = (
        ("single", "Single thread", :steelblue),
        ("default", "Launcher defaults", :darkorange),
    )
    files = [CSV.File(joinpath(@__DIR__, "data", "genoa-$mode.csv")) for (mode, _, _) in modes]
    areas = unique(first(files).area)
    labels = Dict("ode" => "ODE solvers", "chebfun2" => "Chebfun2",
                  "chebfun3" => "Chebfun3", "spin" => "SPIN")
    fig = Figure(size=(920, 660), figure_padding=20)
    for (col, ((_, title, color), rows)) in enumerate(zip(modes, files))
        ax = Axis(fig[1, col]; title, xscale=log10, xlabel="MATLAB / Julia median time",
                  xticks=([0.01, 0.1, 1, 10], ["0.01×", "0.1×", "1×", "10×"]),
                  yticks=(eachindex(areas), [get(labels, a, uppercasefirst(a)) for a in areas]),
                  ygridvisible=false,
                  yticklabelsvisible=(col == 1), yticksvisible=false)
        hlines!(ax, [i + 0.5 for i in 1:length(areas)-1]; color=(:gray, 0.2), linewidth=1)
        vlines!(ax, [1.0]; color=:gray, linestyle=:dash, linewidth=1.5)
        for (i, area) in enumerate(areas)
            cases = filter(row -> row.area == area, rows)
            for (row, offset) in zip(cases, range(-0.28, 0.28; length=length(cases)))
                if ismissing(row.matlab_over_julia)
                    ratio = row.matlab_median_s / row.julia_median_s
                    scatter!(ax, [ratio], [i + offset]; color=:white, marker=:diamond,
                             strokecolor=color, strokewidth=1.5, markersize=9)
                else
                    scatter!(ax, [row.matlab_over_julia], [i + offset]; color, markersize=7)
                end
            end
        end
        limits!(ax, 0.002, 20, length(areas) + 0.5, 0.5)
    end
    return fig
end

function make_figures()
    mkpath(ASSET_DIR)
    @assert Base.get_extension(Chebfun, :ChebfunMakieExt) !== nothing
    set_theme!(Theme(
        size=(720, 330), fontsize=16, backgroundcolor=:white,
        Axis=(; xgridcolor=(:gray, 0.18), ygridcolor=(:gray, 0.18),
              topspinevisible=false, rightspinevisible=false, titlealign=:left),
        Axis3=(; titlealign=:left),
        Lines=(; color=:steelblue, linewidth=2.3),
        Scatter=(; color=:steelblue, markersize=9),
    ))
    save_figure("quick-start", render_example("index.md", "Quick start"); svg=true)
    examples = (
        ("Runge function", "runge", true),
        ("Roots and extrema", "roots-extrema", true),
        ("Boundary value problem", "boundary-value", true),
        ("Dirichlet eigenfunctions", "eigenfunctions", true),
        ("Surface and zero contour", "surface-contour", false),
        ("A function on the sphere", "sphere", false),
        ("Allen–Cahn equation", "allen-cahn", true),
        ("Quadrature grids", "quadrature", true),
    )
    for (title, name, svg) in examples
        save_figure(name, render_example("examples.md", title); svg)
    end
    save_figure("genoa-ratios", genoa_ratios(); svg=true)
end

make_figures()
