using Test
include("setup.jl")

if !isdefined(@__MODULE__, :ChebfunMakieExt)
    @info "Skipping plotting tests. CairoMakie is unavailable."
else
    @testset "plotting" begin
        @test ChebfunMakieExt !== nothing
        @test all(m -> m.module === ChebfunMakieExt, methods(Chebfun.area))
        @test all(m -> m.module === ChebfunMakieExt, methods(Chebfun.plotData))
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
        include("ballfun/render_cairo.jl")
        include("spherefun/render_cairo.jl")
    end
end
