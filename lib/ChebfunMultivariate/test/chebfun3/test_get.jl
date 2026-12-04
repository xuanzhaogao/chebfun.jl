# Port of tests/chebfun3/test_get.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/get" begin
    pref = chebfunpref()
    tol = 1e2 * pref.cheb3Prefs.chebfun3eps
    f = chebfun3((x, y, z) -> cos(x * y * z))
    core, cols, rows, tubes = tucker(f; nargout = 4)
    @test norm([-1, 1, -1, 1, -1, 1] - f.domain) < tol
    @test norm(vec(core) - vec(f.core)) < tol
    @test norm(cols - f.cols) < tol
    @test norm(rows - f.rows) < tol
    @test norm(tubes - f.tubes) < tol
    # (MATLAB f.cols etc. go through get.m:)
    @test get(f, "core") == f.core && get(f, "domain") == f.domain
end
