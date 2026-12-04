using Test

const COMPONENTS = ("misc", "odesolvers", "chebpref", "chebfun", "linop", "chebmatrix", "chebop", "adchebfun", "treeVar", "stringParser", "functionalBlock", "operatorBlock", "trigspec",)
const selected = isempty(ARGS) ? COMPONENTS : ARGS

@testset "ChebfunOperators" begin
    for component in selected
        component in COMPONENTS || error("Unknown ChebfunOperators test component: $component")
        include(joinpath(@__DIR__, component, "runtests.jl"))
    end
end
