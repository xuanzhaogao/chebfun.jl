using Test

const COMPONENTS = ("misc", "chebtech", "chebtech1", "chebtech2", "trigtech",)
const selected = isempty(ARGS) ? COMPONENTS : ARGS

@testset "ChebfunCore" begin
    for component in selected
        component in COMPONENTS || error("Unknown ChebfunCore test component: $component")
        include(joinpath(@__DIR__, component, "runtests.jl"))
    end
end
