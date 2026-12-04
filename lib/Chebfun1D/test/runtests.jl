using Test

const COMPONENTS = ("misc", "chebtech", "trigtech", "singfun", "classicfun", "bndfun", "unbndfun", "fun", "deltafun", "domain", "chebpref", "chebfun",)
const selected = isempty(ARGS) ? COMPONENTS : ARGS

@testset "Chebfun1D" begin
    for component in selected
        component in COMPONENTS || error("Unknown Chebfun1D test component: $component")
        include(joinpath(@__DIR__, component, "runtests.jl"))
    end
end
