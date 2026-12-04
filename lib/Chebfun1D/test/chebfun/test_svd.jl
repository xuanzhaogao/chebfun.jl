# Port of tests/chebfun/test_svd.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: normest

@testset "chebfun/svd" begin
    pref = chebfunpref()

    # Check a simple example.
    f = chebfun(x -> [sin(x), cos(x), exp(x)], [-1, -0.5, 0, 0.5, 1])
    U, S, V = svd(f)
    g = U * S * V'
    @test !U.isTransposed && (normest(f - g) <
                              1e2 * max(vscale(f) * eps(), vscale(g) * eps()))

    @test norm(U' * U - I) < 10 * vscale(U) * eps()
    @test norm(V' * V - I) < 10 * vscale(f) * eps()
    @test isequal(svdvals(f), diag(S))
    @test isequal(svd(f; nargout = 1), diag(S))

    ft = transpose(f)
    U, S, V = svd(ft)
    g = U * S * V'
    @test !V.isTransposed && (normest(ft - g) <
                              1e2 * max(vscale(ft) * eps(), vscale(g) * eps()))

    @test norm(U' * U - I) < 10 * vscale(f) * eps()
    @test norm(V' * V - I) < 10 * vscale(V) * eps()

    # Check error conditions.
    @test try
        svd(f, 1)
        false
    catch ME
        ME.identifier == "CHEBFUN:CHEBFUN:svd:twoArgs"
    end
end
