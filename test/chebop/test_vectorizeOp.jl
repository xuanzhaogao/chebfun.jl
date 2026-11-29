# Port of tests/chebop/test_vectorizeOp.m
using Chebfun, Test, LinearAlgebra

@testset "chebop/vectorizeOp" begin
    # Test that the CHEBOP vectorization method works as expected
    #
    # Not portable: the pass(k,1) checks compare func2str strings of the MATLAB
    # anonymous functions (and MATLAB rewrites `*`, `/`, `^` into `.*`, `./`,
    # `.^` in the source string).  Julia has no func2str and no automatic
    # vectorization: those checks are skipped, the operators are written in
    # their dotted form, and only the pass(k,2) checks (the vectorized function
    # gives the same result) are kept.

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
    # Not portable: pass(1,1) = strcmp(func2str(exactFun), func2str(vecFun))
    @test norm(exactFun(u) - vecFun(u)) == 0

    ## Simple case, already vectorized, with both x and u
    fun = (x, u) -> diff(u, 2) + b .* u .^ 3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The answer we expect (FUN above is already vectorized, so they're identical)
    exactFun = fun
    # Not portable: pass(2,1) = strcmp(func2str(exactFun), func2str(vecFun))
    @test norm(exactFun(x, u) - vecFun(x, u)) == 0

    ## Vectorization needed, scalar case
    # MATLAB: fun = @(u) diff(u, 2) + b*u^3
    fun = u -> diff(u, 2) + b .* u .^ 3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The answer we expect
    exactFun = u -> diff(u, 2) + b .* u .^ 3
    # Not portable: pass(3,1) = strcmp(func2str(exactFun), func2str(vecFun))
    @test norm(exactFun(u) - vecFun(u)) == 0

    ## Vectorization needed, scalar case with both x and u
    # MATLAB: fun = @(x,u) diff(u, 2) + b*u^3
    fun = (x, u) -> diff(u, 2) + b .* u .^ 3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The answer we expect
    exactFun = (x, u) -> diff(u, 2) + b .* u .^ 3
    # Not portable: pass(4,1) = strcmp(func2str(exactFun), func2str(vecFun))
    @test norm(exactFun(x, u) - vecFun(x, u)) == 0

    ## Vectorization needed, scalar case with a CHEBFUN
    # MATLAB: fun = @(u) diff(u, 2) + f*u^3
    fun = u -> diff(u, 2) + f .* u .^ 3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The answer we expect
    exactFun = u -> diff(u, 2) + f .* u .^ 3
    # Not portable: pass(5,1) = strcmp(func2str(exactFun), func2str(vecFun))
    @test norm(exactFun(u) - vecFun(u)) == 0

    ## Vectorization needed, scalar case with a CHEBFUN, both x and u
    # MATLAB: fun = @(x,u) diff(u, 2) + f*u^3
    fun = (x, u) -> diff(u, 2) + f .* u .^ 3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The answer we expect
    exactFun = (x, u) -> diff(u, 2) + f .* u .^ 3
    # Not portable: pass(6,1) = strcmp(func2str(exactFun), func2str(vecFun))
    @test norm(exactFun(x, u) - vecFun(x, u)) == 0

    ## System case, already vectorized
    fun = (x, u, v) -> [diff(u, 2) + b .* u .^ 3 + v .* u ./ h; diff(v, 2) + v .^ 2 ./ c + g .* u ./ v]
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The answer we expect (FUN above is already vectorized, so they're identical)
    exactFun = fun
    # Not portable: pass(7,1) = strcmp(func2str(exactFun), func2str(vecFun))
    @test norm(exactFun(x, u, v) - vecFun(x, u, v)) == 0

    ## System case, partially vectorized
    # MATLAB: fun = @(x,u,v) [diff(u, 2) + b*u.^3+v.*u/h; diff(v,2) + v.^2./c + g*u./v]
    fun = (x, u, v) -> [diff(u, 2) + b .* u .^ 3 + v .* u ./ h; diff(v, 2) + v .^ 2 ./ c + g .* u ./ v]
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The answer we expect
    exactFun = (x, u, v) -> [diff(u, 2) + b .* u .^ 3 + v .* u ./ h;
                             diff(v, 2) + v .^ 2 ./ c + g .* u ./ v]
    # Not portable: pass(8,1) = strcmp(func2str(exactFun), func2str(vecFun))
    @test norm(exactFun(x, u, v) - vecFun(x, u, v)) == 0

    ## System case, no vectorization
    # MATLAB: fun = @(x,u,v) [diff(u, 2) + b*u^3+v*u/h; diff(v,2) + v^2/c + g*u/v]
    fun = (x, u, v) -> [diff(u, 2) + b .* u .^ 3 + v .* u ./ h; diff(v, 2) + v .^ 2 ./ c + g .* u ./ v]
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The answer we expect
    exactFun = (x, u, v) -> [diff(u, 2) + b .* u .^ 3 + v .* u ./ h;
                             diff(v, 2) + v .^ 2 ./ c + g .* u ./ v]
    # Not portable: pass(9,1) = strcmp(func2str(exactFun), func2str(vecFun))
    @test norm(exactFun(x, u, v) - vecFun(x, u, v)) == 0

    ## For a function handle, will get the same results
    s = sin
    sVec = chebop_vectorizeOp(s)
    # Not portable: pass(10,1) = strcmp(func2str(s), func2str(sVec))
    @test norm(s(u) - sVec(u)) == 0
end
