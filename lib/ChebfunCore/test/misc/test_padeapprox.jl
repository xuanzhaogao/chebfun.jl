# Port of tests/misc/test_padeapprox.m
using ChebfunCore, Test, LinearAlgebra

@testset "misc/padeapprox" begin
    tol = 1e-10

    f = x -> (x^4 - 3) / ((x + 3.2) * (x - 2.2))
    r, a, b, mu, nu, poles, residues = padeapprox(f, 10, 10; nargout = 7)
    @test (mu == 4) && (nu == 2) &&
          (maximum(abs.(ChebfunCore.msort(poles) - [-3.2, 2.2])) < tol)

    c = [1, 1im]
    r, a, b = padeapprox(c, 0, 1; nargout = 3)
    @test (abs(a[1] - 1) < 1e-10) && (abs(b[2] - (-1im)) < tol)

    f = x -> x / (1 - x)
    r, a, b, mu, nu, poles, residues = padeapprox(f, 5, 6, nothing, 0.5; nargout = 7)
    @test (mu == 1) && (nu == 1) && norm(a - [0, 1]) < tol &&
          norm(b - [1, -1]) < tol && abs(poles[1] - 1) < tol && abs(residues[1] + 1) < tol
end
