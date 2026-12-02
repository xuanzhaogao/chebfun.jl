# Port of tests/chebop/test_vectorizeOp.m
using Chebfun, Test, LinearAlgebra

const _chebop_test_productAlias = *

@testset "chebop/vectorizeOp" begin
    # Test that the CHEBOP vectorization method works as expected
    # Check handle identity in place of MATLAB’s source-string comparisons.

    ## Setup
    # Domain and some of CHEBFUNs
    d = [1, 3]
    x = chebfun(x -> x, d)
    f = exp(sin(4 * x))
    g = cos(x .^ 2) .^ 2
    h = 1 ./ (5 + x .^ 2)
    u = sin(5 * x .^ 2)
    v = exp(x / 2)
    # Some parameters
    b = 4 * pi
    c = -5 * exp(1)

    ## Simple case, already vectorized
    fun = u -> diff(u, 2) + b .* u .^ 3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The answer we expect (FUN above is already vectorized, so they're identical)
    exactFun = fun
    @test vecFun === fun
    @test norm(exactFun(u) - vecFun(u)) == 0

    ## Simple case, already vectorized, with both x and u
    fun = (x, u) -> diff(u, 2) + b .* u .^ 3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The answer we expect (FUN above is already vectorized, so they're identical)
    exactFun = fun
    @test vecFun === fun
    @test norm(exactFun(x, u) - vecFun(x, u)) == 0

    ## Vectorization needed, scalar case
    fun = u -> diff(u, 2) + b * u^3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun !== fun
    # The answer we expect
    exactFun = u -> diff(u, 2) + b .* u .^ 3
    @test norm(exactFun(u) - vecFun(u)) == 0

    ## Vectorization needed, scalar case with both x and u
    fun = (x, u) -> diff(u, 2) + b * u^3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun !== fun
    # The answer we expect
    exactFun = (x, u) -> diff(u, 2) + b .* u .^ 3
    @test norm(exactFun(x, u) - vecFun(x, u)) == 0

    ## Vectorization needed, scalar case with a CHEBFUN
    fun = u -> diff(u, 2) + f * u^3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun !== fun
    # The answer we expect
    exactFun = u -> diff(u, 2) + f .* u .^ 3
    @test norm(exactFun(u) - vecFun(u)) == 0

    ## Vectorization needed, scalar case with a CHEBFUN, both x and u
    fun = (x, u) -> diff(u, 2) + f * u^3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun !== fun
    # The answer we expect
    exactFun = (x, u) -> diff(u, 2) + f .* u .^ 3
    @test norm(exactFun(x, u) - vecFun(x, u)) == 0

    ## System case, already vectorized
    fun = (x, u, v) -> [diff(u, 2) + b .* u .^ 3 + v .* u ./ h; diff(v, 2) + v .^ 2 ./ c + g .* u ./ v]
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The answer we expect (FUN above is already vectorized, so they're identical)
    exactFun = fun
    @test vecFun === fun
    @test norm(exactFun(x, u, v) - vecFun(x, u, v)) == 0

    ## System case, partially vectorized
    fun = (x, u, v) -> [diff(u, 2) + b * u .^ 3 + v .* u / h; diff(v, 2) + v .^ 2 ./ c + g * u ./ v]
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun !== fun
    # The answer we expect
    exactFun = (x, u, v) -> [diff(u, 2) + b .* u .^ 3 + v .* u ./ h;
                             diff(v, 2) + v .^ 2 ./ c + g .* u ./ v]
    @test norm(exactFun(x, u, v) - vecFun(x, u, v)) == 0

    ## System case, no vectorization
    fun = (x, u, v) -> [diff(u, 2) + b * u^3 + v * u / h; diff(v, 2) + v^2 / c + g * u / v]
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun !== fun
    # The answer we expect
    exactFun = (x, u, v) -> [diff(u, 2) + b .* u .^ 3 + v .* u ./ h;
                             diff(v, 2) + v .^ 2 ./ c + g .* u ./ v]
    @test norm(exactFun(x, u, v) - vecFun(x, u, v)) == 0

    ## For a function handle, will get the same results
    s = sin
    sVec = chebop_vectorizeOp(s)
    @test sVec === s
    @test norm(s(u) - sVec(u)) == 0

    # Vector arguments, a captured coefficient, and a runtime exponent.
    fun = (u, p) -> b * u^p
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun([1, 2, 3], 2) == b .* [1, 4, 9]

    # A named call to the same function is outside the operator rewrite.
    fun = u -> _chebop_test_productAlias([1 2; 3 4], u)
    @test chebop_vectorizeOp(fun) === fun
    @test chebop_vectorizeOp(fun)([1, 2]) == [5, 11]
end
