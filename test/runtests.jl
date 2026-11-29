# Runs the test suites of all components (test/<component>/runtests.jl).
using Test

const TEST_COMPONENTS = [
    "misc", "odesolvers", "cheb", "chebtech", "chebtech1", "chebtech2", "trigtech", "singfun",
    "classicfun", "bndfun", "unbndfun", "fun", "deltafun", "domain", "chebpref",
    "chebfun", "linop", "chebmatrix", "chebop", "adchebfun", "treeVar", "stringParser",
    "functionalBlock", "operatorBlock", "trigspec", "chebfun2", "chebfun2v",
    "chebfun3", "chebfun3v", "chebfun3t", "spherefun", "spherefunv", "diskfun",
    "diskfunv", "ballfun", "ballfunv", "spinop", "spinop2", "spinop3",
    "spinopsphere", "spinpref", "spinpref2", "spinpref3", "spinprefsphere",
    "spinscheme", "chebop2", "plotting",
]

# Optionally restrict to some components: julia test/runtests.jl chebtech singfun
const selected = isempty(ARGS) ? TEST_COMPONENTS : ARGS

@testset "Chebfun.jl" begin
    for c in selected
        f = joinpath(@__DIR__, c, "runtests.jl")
        isfile(f) && include(f)
    end
end
