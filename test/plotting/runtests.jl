using Test
include("setup.jl")

if !isdefined(@__MODULE__, :ChebfunPlotsExt)
    @info "Skipping plotting tests. Load Plots.jl or make RecipesBase and PlotUtils available."
else
    @testset "plotting" begin
        @test ChebfunPlotsExt !== nothing
        @test all(m -> m.module === ChebfunPlotsExt, methods(Chebfun.area))
        @test all(m -> m.module === ChebfunPlotsExt, methods(Chebfun.plotData))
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
