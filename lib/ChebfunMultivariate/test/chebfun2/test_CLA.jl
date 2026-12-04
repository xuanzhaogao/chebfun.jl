using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_CLA.m
@testset "chebfun2/CLA" begin
    pref = chebfunpref()
    tol = 200 * pref.cheb2Prefs.chebfun2eps
    seedRNG(0)
    gam = 10
    # Add some Gaussians:
    f = (x, y) -> 0.0
    for n in 1:20
        x0 = 2 * rand() - 1
        y0 = 2 * rand() - 1
        df = (x, y) -> exp(-gam * ((x - x0)^2 + (y - y0)^2))
        fold = f
        f = (x, y) -> fold(x, y) + df(x, y)
    end
    # Make a CHEBFUN2:
    F = chebfun2(f)
    # Check QR of a chebfun2
    # Test QR of the columns:
    Q, R = qr(F.cols; nargout = 2)
    @test norm(Q * R - F.cols) < tol
    # Test QR of the rows:
    Q, R = qr(F.rows; nargout = 2)
    @test norm(Q * R - F.rows) < tol
    # Check CDR
    C, D, R = cdr(F; nargout = 3)
    # Make D positive:
    for k in 1:size(D, 2)
        if D[k, k] < 0
            D[k, k] = -D[k, k]
            C = C * Diagonal([j == k ? -1.0 : 1.0 for j in 1:size(D, 2)])  # C(:, k) = -C(:,k)
        end
    end
    G1 = (C * D) * transpose(R)
    @test norm(G1 - F) < tol
    @test norm(F - G1) < tol
    G2 = C * (D * transpose(R))
    @test norm(G2 - F) < tol
    @test norm(F - G2) < tol
    G3 = (C * sqrt.(D)) * (sqrt.(D) * transpose(R))
    @test norm(G3 - F) < tol
    @test norm(F - G3) < tol
end
