# Port of tests/diskfun/test_diag.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
@testset "diskfun/diag" begin
    tol = 10 * chebfunpref().cheb2Prefs.chebfun2eps
    # Diagonal of zero function is always zero.
    f = diskfun_coeffs2diskfun(0)
    @test iszero(diag(f))
    ff = (th, r) -> exp(-r^2 * cos(th) * cos(th))
    f = diskfun(ff, "polar")
    Random.seed!(10062001)
    alp = pi .* (1 .- 2 .* rand(10))
    for j in eachindex(alp)
        g = chebfun(r -> ff(alp[j], r), [-1, 1])
        d = diag(f, alp[j])
        # (The MATLAB test stores norm(g-d) in pass(1+j), which passes for
        # any nonzero value; the intent is checked.)
        @test norm(g - d) < tol
    end
    try
        d = diag(f, 10 * pi)
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:DISKFUN:diag:angleOutOfRange"
    end
end
