# Port of tests/chebfun/test_diag.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun/diag" begin
    pref = chebfunpref()
    tol = 1e-15

    ## No breakpoints
    x = chebfun(x -> x, [-1, 6])
    f = sin(x)
    g = cos(4 * x)
    # needs chebop: operatorBlock (mult, mtimes with a chebfun)
    @test_broken begin
        D = diag(f)
        norm(D * g - f .* g) < tol
    end

    ## Breakpoints in g
    # needs chebop: operatorBlock (mult, mtimes with a chebfun)
    @test_broken begin
        D = diag(f)
        x = chebfun(x -> x, [-1, 4, 6])
        g = cos(4 * x)
        norm(D * g - f .* g) < tol
    end

    ## Breakpoints in f and g
    # needs chebop: operatorBlock (mult, mtimes with a chebfun)
    @test_broken begin
        D = diag(f)
        x = chebfun(x -> x, [-1, 4, 6])
        f = sin(x)
        g = cos(4 * x)
        norm(D * g - f .* g) < 10 * tol
    end
end
