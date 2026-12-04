# Port of tests/chebfun3/test_uminus.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/uminus" begin
    pref = chebfunpref()
    tol = 1e5 * pref.cheb3Prefs.chebfun3eps
    dom = [-1 1 -1 1 -1 1;
           -2 2 -2 2 -2 2;
           -1 pi 0 2pi -pi pi]
    for j in 1:size(dom, 1)
        f = chebfun3((x, y, z) -> cos(x * y * z), dom[j, :])
        uminusF = chebfun3((x, y, z) -> -cos(x * y * z), dom[j, :])
        tolk = norm(dom[j, :], Inf) * tol
        @test norm((-f) - uminusF) < tolk
    end
end
