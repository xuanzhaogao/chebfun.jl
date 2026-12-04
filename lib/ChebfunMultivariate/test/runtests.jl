using Test

const COMPONENTS = ("misc", "chebfun", "chebfun2", "chebfun2v", "chebfun3", "chebfun3v", "chebfun3t", "chebop2",)
const selected = isempty(ARGS) ? COMPONENTS : ARGS

@testset "ChebfunMultivariate" begin
    for component in selected
        component in COMPONENTS || error("Unknown ChebfunMultivariate test component: $component")
        include(joinpath(@__DIR__, component, "runtests.jl"))
    end
end
