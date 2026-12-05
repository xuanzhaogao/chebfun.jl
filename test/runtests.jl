# Runs umbrella tests by default and the monorepo suites on request.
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

const UMBRELLA_COMPONENTS = ("misc", "cheb", "spinop", "plotting")
const SUBPACKAGES = (
    :ChebfunCore,
    :Chebfun1D,
    :ChebfunOperators,
    :ChebfunMultivariate,
    :ChebfunGeometries,
    :ChebfunSpin,
)
const REPO_ROOT = dirname(@__DIR__)
const umbrella_only = isempty(ARGS) || ARGS == ["umbrella"]
const selected = isempty(ARGS) ? UMBRELLA_COMPONENTS :
                 ARGS == ["umbrella"] ? ("misc", "cheb", "spinop") :
                 ARGS == ["all"] ? TEST_COMPONENTS : ARGS
const SUITE_DIRS = umbrella_only ? (@__DIR__,) :
    (@__DIR__, (joinpath(REPO_ROOT, "lib", String(pkg), "test") for pkg in SUBPACKAGES)...)

umbrella_only || include("facade_imports.jl")

@testset "Chebfun.jl" begin
    for component in selected
        component in TEST_COMPONENTS || error("Unknown Chebfun test component: $component")
        if component in ("cheb", "plotting") || umbrella_only
            include(joinpath(@__DIR__, component, "runtests.jl"))
            continue
        end
        @testset "$component" begin
            files = String[]
            for dir in SUITE_DIRS
                dir = joinpath(dir, component)
                isdir(dir) || continue
                for file in readdir(dir)
                    startswith(file, "test_") && endswith(file, ".jl") || continue
                    push!(files, joinpath(dir, file))
                end
            end
            for file in sort!(files; by=basename)
                include(facade_test_expr, file)
            end
        end
    end
end
