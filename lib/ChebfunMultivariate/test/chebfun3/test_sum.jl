# Port of tests/chebfun3/test_sum.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/sum" begin
    pref = chebfunpref()
    tol = 1e4 * pref.cheb3Prefs.chebfun3eps

    ff = "x.^2 + 4*y - 5*z"
    dom = [11, 14, 7, 10, 5, 9]
    f = chebfun3(ff, dom)
    @test norm(sum(f) - chebfun2((y, z) -> 12y - 15z + 471, dom[3:6])) < tol
    @test norm(sum(f, [1]) - chebfun2((y, z) -> 12y - 15z + 471, dom[3:6])) < tol
    @test norm(sum(f, [2]) - chebfun2((x, z) -> 3x^2 - 15z + 102, [dom[1:2]; dom[5:6]])) < tol
    @test norm(sum(f, [3]) - chebfun2((x, y) -> 4x^2 + 16y - 140, dom[1:4])) < tol

    dom = [-2, 3, -2, 2, -5, -3]
    # Make sure there is no bug when f has no x/y/z coordinate and we
    # integrate over x, y or z:
    for (ff, d, ex) in Any[
            ((x, y, z) -> cos(y) + sin(z), 1, (y, z) -> 5 * (cos(y) + sin(z))),
            ((x, y, z) -> cos(x) + sin(z), 1, (y, z) -> sin(3) + sin(2) + 5 * sin(z)),
            ((x, y, z) -> cos(x) + sin(y), 1, (y, z) -> sin(3) + sin(2) + 5 * sin(y)),
            ((x, y, z) -> cos(y) + sin(z), 2, (x, z) -> 2 * sin(2) + 4 * sin(z)),
            ((x, y, z) -> cos(x) + sin(z), 2, (x, z) -> 4 * (cos(x) + sin(z))),
            ((x, y, z) -> cos(x) + sin(y), 2, (x, z) -> 4 * cos(x)),
            ((x, y, z) -> cos(y) + sin(z), 3, (x, y) -> 2 * cos(y) + cos(5) - cos(3)),
            ((x, y, z) -> cos(x) + sin(z), 3, (x, y) -> 2 * cos(x) + cos(5) - cos(3)),
            ((x, y, z) -> cos(x) + sin(y), 3, (x, y) -> 2 * (cos(x) + sin(y)))]
        f = chebfun3(ff, dom)
        d2 = d == 1 ? dom[3:6] : (d == 2 ? [dom[1:2]; dom[5:6]] : dom[1:4])
        @test norm(sum(f, d) - chebfun2(ex, d2)) < tol
    end
end
