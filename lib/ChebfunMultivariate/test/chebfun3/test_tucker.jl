# Port of tests/chebfun3/test_tucker.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "chebfun3/tucker" begin
    pref = chebfunpref()
    tol = 1000 * pref.cheb3Prefs.chebfun3eps
    ndgrid3(x, y, z) = ([x[i] for i in eachindex(x), j in eachindex(y), k in eachindex(z)],
                        [y[j] for i in eachindex(x), j in eachindex(y), k in eachindex(z)],
                        [z[k] for i in eachindex(x), j in eachindex(y), k in eachindex(z)])

    f = chebfun3((x, y, z) -> cos(x * y * z))
    fCore, fCols, fRows, fTubes = tucker(f; nargout = 4)
    x = ChebfunCore.linspace(-1, 1, 100)
    xx, yy, zz = ndgrid3(x, x, x)
    fVals = f(xx, yy, zz)
    stVal = txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, fCore, fCols(x, :), 1), fRows(x, :), 2),
                fTubes(x, :), 3)
    err = norm(vec(stVal) - vec(fVals))
    @test err < tol

    f = chebfun3((x, y, z) -> cos(x * y * z), [-3, 4, -1, 3, 2, 4])
    fCore, fCols, fRows, fTubes = tucker(f; nargout = 4)
    x = ChebfunCore.linspace(-3, 4, 100)
    y = ChebfunCore.linspace(-1, 3, 100)
    z = ChebfunCore.linspace(2, 4, 100)
    xx, yy, zz = ndgrid3(x, y, z)
    fVals = f(xx, yy, zz)
    stVal = txm(ChebFun3, txm(ChebFun3, txm(ChebFun3, fCore, fCols(x, :), 1), fRows(y, :), 2),
                fTubes(z, :), 3)
    err = norm(vec(stVal) - vec(fVals))
    @test err < tol

    core = tucker(f)
    @test norm(vec(fCore) - vec(core)) < tol
end
