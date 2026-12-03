using Chebfun, Test

if any(name -> Base.find_package(name) === nothing, ("RecipesBase", "PlotUtils"))
    @info "Skipping plotting tests. RecipesBase and PlotUtils are required."
else
    import RecipesBase, PlotUtils
    const ChebfunPlotsExt = Base.get_extension(Chebfun, :ChebfunPlotsExt)

    @testset "plotting" begin
        @test ChebfunPlotsExt !== nothing
        for component in (
            ".", "ballfun", "ballfunv", "chebfun", "chebfun2", "chebfun2v", "chebfun3",
            "chebfun3v", "chebmatrix", "chebop", "diskfun", "diskfunv", "misc",
            "spherefun", "spherefunv", "treeVar",
        )
            dir = joinpath(@__DIR__, component)
            for file in sort(readdir(dir))
                startswith(file, "test_") && endswith(file, ".jl") || continue
                include(joinpath(dir, file))
            end
        end
        include("../ballfun/render_gr.jl")
        include("../spherefun/test_render_gr.jl")
    end
end
