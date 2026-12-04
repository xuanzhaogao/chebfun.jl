using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra, Random
using ChebfunCore: linspace, vals2coeffs
using ChebfunMultivariate: _sa_meshgrid as meshgrid
# Port of tests/chebfun2/test_mixed_tech.m
@testset "chebfun2/mixed_tech" begin
    pref = chebfunpref()
    tol = 1e2 * pref.cheb2Prefs.chebfun2eps
    ## 'trig' in one or both dimensions
    # Construct from function handle
    u = (x, y) -> sin(2 * pi * x) * cos(2 * pi * y)
    f1 = chebfun2(u, "trigx")
    f2 = chebfun2(u, "periodicy")
    f3 = chebfun2(u, "trig")
    f4 = chebfun2(u)
    @test norm(f1 - f2) < tol
    @test norm(f2 - f3) < tol
    @test norm(f3 - f4) < tol
    # Construct from data
    m = 31
    n = 32
    u = (x, y) -> sin(2 * pi * x) * cos(2 * pi * y)
    xc, yc = chebpts2(n, m)
    xt, yt = meshgrid(trigpts(n), trigpts(m))
    f1 = chebfun2(u.(xt, yc), "trigx")
    f2 = chebfun2(u.(xc, yt), "periodicy")
    f3 = chebfun2(u.(xt, yt), "trig")
    f4 = chebfun2(u.(xc, yc))
    @test norm(f1 - f2) < tol
    @test norm(f2 - f3) < tol
    @test norm(f3 - f4) < tol
    ## 'equi' in one or both dimensions
    m = 31
    n = 32
    u = (x, y) -> sin(x * y)
    xc, yc = chebpts2(n, m)
    xe, ye = meshgrid(linspace(-1, 1, n), linspace(-1, 1, m))
    f1 = chebfun2(u.(xe, yc), "equix")
    f2 = chebfun2(u.(xc, ye), "equiy")
    f3 = chebfun2(u.(xe, ye), "equi")
    f4 = chebfun2(u.(xc, yc))
    @test norm(f1 - f2) < tol
    @test norm(f2 - f3) < tol
    @test norm(f3 - f4) < tol
    ## 'coeffs' in one or both dimensions
    m = 31
    n = 32
    u = (x, y) -> sin(x * y)
    xc, yc = chebpts2(n, m)
    vals_vals = u.(xc, yc)
    vals_coeffs = vals2coeffs(ChebTech2, vals_vals)
    coeffs_vals = permutedims(vals2coeffs(ChebTech2, permutedims(vals_vals)))
    coeffs_coeffs = permutedims(vals2coeffs(ChebTech2, permutedims(vals_coeffs)))
    f1 = chebfun2(u)
    f2 = chebfun2(coeffs_vals, "coeffsx")
    f3 = chebfun2(vals_coeffs, "coeffsy")
    f4 = chebfun2(coeffs_coeffs, "coeffs")
    @test norm(f1 - f2) < tol
    @test norm(f2 - f3) < tol
    @test norm(f3 - f4) < tol
    ## 'trig' and 'coeffs' in one or both dimensions
    m = 31
    n = 32
    u = (x, y) -> sin(2 * pi * x) * cos(2 * pi * y)
    xc, yc = chebpts2(n, m)
    xt, yt = meshgrid(trigpts(n), trigpts(m))
    trigvals_chebvals = u.(xt, yc)
    chebvals_trigvals = u.(xc, yt)
    trigvals_trigvals = u.(xt, yt)
    trigvals_chebcoeffs = vals2coeffs(ChebTech2, trigvals_chebvals)
    trigcoeffs_trigvals = permutedims(vals2coeffs(TrigTech, permutedims(trigvals_trigvals)))
    trigcoeffs_chebvals = permutedims(vals2coeffs(TrigTech, permutedims(trigvals_chebvals)))
    trigcoeffs_chebcoeffs = permutedims(vals2coeffs(TrigTech, permutedims(trigvals_chebcoeffs)))
    chebvals_trigcoeffs = vals2coeffs(TrigTech, chebvals_trigvals)
    f1 = chebfun2(u)
    f2 = chebfun2(trigcoeffs_chebvals, "coeffsx", "trigx")
    f3 = chebfun2(trigvals_chebcoeffs, "coeffsy", "trigx")
    f4 = chebfun2(trigcoeffs_chebcoeffs, "coeffs", "trigx")
    f5 = chebfun2(trigcoeffs_trigvals, "trig", "coeffsx")
    f6 = chebfun2(chebvals_trigcoeffs, "trigy", "coeffsy")
    @test norm(f1 - f2) < tol
    @test norm(f2 - f3) < tol
    @test norm(f3 - f4) < tol
    @test norm(f4 - f5) < tol
    @test norm(f5 - f6) < tol
    ## Preferences in one or both dimensions
    p = chebfunpref(pref)
    p.tech = TrigTech
    f = chebfun2((x, y) -> sin(2 * pi * x) * y, (p, []))
    g = chebfun2((x, y) -> sin(2 * pi * x) * y)
    @test norm(f - g) < tol
    f = chebfun2((x, y) -> sin(2 * pi * y) * x, ([], p))
    g = chebfun2((x, y) -> sin(2 * pi * y) * x)
    @test norm(f - g) < tol
    f = chebfun2((x, y) -> sin(2 * pi * x) * sin(2 * pi * y), (p, p))
    g = chebfun2((x, y) -> sin(2 * pi * x) * sin(2 * pi * y))
    @test norm(f - g) < tol
    ## The last argument takes precedence
    f = chebfun2((x, y) -> sin(2 * pi * x) * y, "trig", "trigx")
    g = chebfun2((x, y) -> sin(2 * pi * x) * y, "trigx")
    @test norm(f - g) < tol
    m = 31
    n = 32
    u = (x, y) -> sin(x * y)
    xx, yy = meshgrid(linspace(-1, 1, n), linspace(-1, 1, m))
    uu = u.(xx, yy)
    f = chebfun2(uu, "equix", "equi")
    g = chebfun2(uu, "equi")
    @test norm(f - g) < tol
    prefx = chebfunpref(pref)
    prefx.tech = TrigTech
    f = chebfun2((x, y) -> x, (prefx, []), pref)
    g = chebfun2((x, y) -> x, pref)
    @test norm(f - g) < tol
end
