using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_padua.m
@testset "chebfun2/padua" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb2Prefs.chebfun2eps
    seedRNG(0)
    err = zeros(3)
    ## Test ordering of PADUAPTS is consistent with PADPTS():
    x = paduapts(2)
    pdpts = [1 0.5
             1 -1
             0 1
             0 -0.5
             -1 0.5
             -1 -1]
    err[1] = opnorm(x - pdpts)
    ## Test construction from PADPUAPTS():
    # Small example on random data:
    dom = [-2, 2, -2, 7]
    F = chebfun2(rand(4, 4), dom)
    x = paduapts(6, dom)
    f = feval(F, x[:, 1], x[:, 2])
    G = chebfun2(f, dom, "padua")
    err[2] = norm(F - G)
    # Larger example:
    dom = [-1.3, 1, -1, 1.5]
    FF = (x, y) -> sin((x + 0.3) * (y - 0.2) + x^2 + 0.4)
    x = paduapts(150, dom)
    f = FF.(x[:, 1], x[:, 2])
    G = chebfun2(f, dom, "padua")
    err[3] = norm(FF(0, 0) - G(0, 0))
    @test all(err .< tol)
end
