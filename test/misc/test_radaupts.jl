# Port of tests/misc/test_radaupts.m
# (MATLAB's row vector of weights w is a Julia Vector; w*x -> w'*x.)
using Chebfun, Test, LinearAlgebra

@testset "misc/radaupts" begin
    # Choose a tolerance:
    tol = 1e-14

    n = 42
    x = radaupts(n)
    @test size(x) == (n,)
    x, w, v = radaupts(n; nargout = 3)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(w' * x) < tol && abs(w' * x .^ 2 - 2 / 3) < tol
    @test abs(x[37] - 0.908847278001044) < tol
    @test abs(w[37] - 0.031190846817016) < tol
    @test abs(v[37] + 0.171069152683909) < tol
    @test x[1] == -1

    n = 8
    alp = 0.3
    bet = 1.2
    x, w, v = radaupts(n, alp, bet; nargout = 3)
    # needs arith: power of chebfuns giving singular chebfuns ((1-x)^alp), times
    @test_broken begin
        xc = chebfun(x -> x)
        err = zeros(2 * n - 1 - 1 + 1)
        for k in 0:2 * n - 1 - 1
            Tk = chebpoly(k)
            F = (1 - xc) .^ alp .* (1 + xc) .^ bet .* Tk
            err[k+1] = sum(F) - dot(w, Tk(x))
        end
        norm(err, Inf) < tol
    end
    v2 = baryWeights(x)
    @test norm(v - v2, Inf) < tol || norm(v + v2, Inf) < tol
end
