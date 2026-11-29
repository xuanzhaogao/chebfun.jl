using Chebfun, Test, LinearAlgebra, Random
using Chebfun: linspace, _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_complex.m
@testset "chebfun2/complex" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    f = chebfun2((x, y) -> cos(x * y))
    @test norm(f - complex(f)) < tol
    @test norm(f + im * f - complex(f, f)) < tol
end
