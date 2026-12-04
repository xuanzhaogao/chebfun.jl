# Port of tests/chebfun/test_residue.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "chebfun/residue" begin
    pref = chebfunpref()

    f = chebfun(x -> (x - 1.1) * (x^2 + 1) * (x - 10im), pref)
    g = chebfun(x -> x^5, pref)
    tol = 100 * eps()
    pexact = [10im, 1.1, -1im, 1im]
    @test begin
        r, p, k = residue(g, f)
        norm(sort(real(p)) - sort(real(pexact))) +
            norm(sort(imag(p)) - sort(imag(pexact))) < 10 * tol
    end
    @test begin
        r, p, k = residue(g, f)
        G, F = residue(r, p, k)
        normest(g .* F - G .* f) ./ vscale(g .* F) < 10 * tol * vscale(k)
    end
    @test begin
        r, p, k = residue(g, f)
        normest(k - chebfun(x -> x + 10im + 1.1)) < 10 * tol
    end

    # Check syntax which substitutes 0 for empty third argument.
    B, A = residue([1, 1], [1, -1], chebfun())
    @test (normest(B - chebfun(x -> 2 * x)) < tol) &&
          (normest(A - chebfun(x -> x^2 - 1)) < tol)
end
