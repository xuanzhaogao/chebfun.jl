# Port of tests/chebfun3/test_uplus.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/uplus" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb3Prefs.chebfun3eps
    dom = [-1 1 -1 1 -1 1;
           -2 2 -2 2 -2 2;
           -1 pi 0 2pi -pi pi]
    for j in 1:size(dom, 1)
        f = chebfun3((x, y, z) -> cos(x * y * z), dom[j, :])
        uplusF = +f
        tolj = norm(dom[j, :], Inf) * tol
        @test norm(f - uplusF) < tolj
    end
end
