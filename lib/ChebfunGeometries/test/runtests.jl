using Test

const COMPONENTS = ("misc", "chebfun", "chebfun2", "chebfun2v", "chebfun3", "chebfun3v", "spherefun", "spherefunv", "diskfun", "diskfunv", "ballfun", "ballfunv",)
const selected = isempty(ARGS) ? COMPONENTS : ARGS

@testset "ChebfunGeometries" begin
    for component in selected
        component in COMPONENTS || error("Unknown ChebfunGeometries test component: $component")
        include(joinpath(@__DIR__, component, "runtests.jl"))
    end
end
