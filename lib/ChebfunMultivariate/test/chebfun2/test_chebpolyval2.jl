using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_chebpolyval2.m
@testset "chebfun2/chebpolyval2" begin
    pref = chebfunpref()
    tol = 100 * pref.cheb2Prefs.chebfun2eps
    kind = 2
    if pref.tech == ChebTech2
        kind = 2
    elseif pref.tech == ChebTech1
        kind = 1
    end
    # check the trunk chebpolyval2 command.
    n = 20
    T = chebpoly(n)
    N = 5 * n
    xx, yy = chebfun2_chebpts2(N, N, [-1, 1, -1, 1], kind)
    A = T(xx) .* T(yy)
    C = zeros(N, N)
    C[n+1, n+1] = 1
    X = chebfun2_coeffs2vals(C)
    @test opnorm(A - X) < 100 * tol
    # check the @chebfun2/chebpolyval2 command.
    f = chebfun2((x, y) -> cos(x * y) + sin(x) + exp(y))
    A1, A2, A3 = chebpolyval2(f; nargout = 3)
    X = chebpolyval2(f)
    @test opnorm(X - A1 * A2 * transpose(A3)) < tol
    # Check when degree in x \neq degree in y:
    A = rand(3, 4)
    f = chebfun2(A)
    B = chebpolyval2(f)
    @test opnorm(A - B) < tol
end
