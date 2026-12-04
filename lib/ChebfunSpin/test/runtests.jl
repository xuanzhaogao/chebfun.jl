using Test

const COMPONENTS = ("spinop", "spinop2", "spinop3", "spinopsphere", "spinpref", "spinpref2", "spinpref3", "spinprefsphere", "spinscheme",)
const selected = isempty(ARGS) ? COMPONENTS : ARGS

@testset "ChebfunSpin" begin
    for component in selected
        component in COMPONENTS || error("Unknown ChebfunSpin test component: $component")
        include(joinpath(@__DIR__, component, "runtests.jl"))
    end
end
