# Port of tests/misc/test_lobpts.m
# (MATLAB's row vector of weights w is a Julia Vector; w*x -> w'*x.)
using Chebfun, Test, LinearAlgebra

@testset "misc/lobpts" begin
    # Choose a tolerance:
    tol = 1e-14

    n = 42
    x = lobpts(n)
    @test size(x) == (n,)
    x, w, v = lobpts(n; nargout = 3)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(w' * x) < tol && abs(w' * x .^ 2 - 2 / 3) < tol
    @test abs(x[37] - 0.922259214258616) < tol
    @test abs(w[37] - 0.029306411216166) < tol
    @test abs(v[37] + 0.622355798366776) < tol
    @test x[1] == -1 && x[n] == 1

    n = 8
    alp = 0.3
    bet = 1.2
    x, w, v = lobpts(n, alp, bet; nargout = 3)
    # (pass(8) integrates (1-x)^alp (1+x)^bet T_k(x) with singular chebfuns;
    # it needs chebfun('x'), chebpoly and singfun sums -- skipped.)
    v2 = baryWeights(x)
    @test norm(v - v2, Inf) < tol || norm(v + v2, Inf) < tol
end
