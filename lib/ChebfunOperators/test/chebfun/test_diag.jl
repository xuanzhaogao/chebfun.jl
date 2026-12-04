# Port of tests/chebfun/test_diag.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebfun/diag" begin
    pref = chebfunpref()
    tol = 1e-15

    ## No breakpoints
    x = chebfun(x -> x, [-1, 6])
    f = sin(x)
    g = cos(4 * x)
    @test begin
        D = diag(f)
        norm(D * g - f .* g) < tol
    end

    ## Breakpoints in g
    @test begin
        D = diag(f)
        x = chebfun(x -> x, [-1, 4, 6])
        g = cos(4 * x)
        norm(D * g - f .* g) < tol
    end

    ## Breakpoints in f and g
    @test begin
        D = diag(f)
        x = chebfun(x -> x, [-1, 4, 6])
        f = sin(x)
        g = cos(4 * x)
        norm(D * g - f .* g) < 10 * tol
    end
end
