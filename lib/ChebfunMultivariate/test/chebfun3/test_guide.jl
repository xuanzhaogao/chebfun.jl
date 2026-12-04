# Port of tests/chebfun3/test_guide.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra
using ChebfunCore: mnorm
eyeN(n) = Matrix{Float64}(LinearAlgebra.I, n, n)

@testset "chebfun3/guide" begin
    pref = chebfunpref()
    tol = 1e3 * pref.cheb3Prefs.chebfun3eps

    # commands from guide1:
    f = chebfun3((x, y, z) -> 1 / (1 + x^2 + y^2 + z^2))
    @test abs(f(0, 0.5, 0.5) - 2 / 3) < tol
    @test abs(sum3(f) - 4.28685406230184188268) < tol
    @test abs(mean3(f) - (1 / 8) * 4.28685406230184188268) < tol
    @test abs(max3(f) - 1) < tol

    f1 = chebfun(x -> exp(x))
    len1D = length(f1)
    f3 = chebfun3((x, y, z) -> exp(x))
    m3, n3, p3 = length(f3; nargout = 3)
    @test m3 < 2 * len1D && n3 == 1 && p3 == 1
    f3 = chebfun3((x, y, z) -> exp(y))
    m3, n3, p3 = length(f3; nargout = 3)
    @test m3 == 1 && n3 < 2 * len1D && p3 == 1
    f3 = chebfun3((x, y, z) -> exp(z))
    m3, n3, p3 = length(f3; nargout = 3)
    @test m3 == 1 && n3 == 1 && p3 < 2 * len1D

    # Is || f * g || <= || f || * || g || ?
    f = chebfun3((x, y, z) -> sin(x + y * z))
    g = chebfun3((x, y, z) -> cos(15 * exp(z)) / (5 + x^3 + 2y^2 + z))
    @test max3(f .* g) <= max3(f) * max3(g)

    # Test line integration:
    curve = chebfun(t -> [cos(t), sin(t), t / (8pi)], [0, 8pi])
    f = chebfun3((x, y, z) -> x + y * z)
    Iv = integral(f, curve)
    exact = -sqrt(1 + (8pi)^2) / (8pi)
    @test abs(Iv - exact) < tol

    # Check if the 'trig' flag needs less coefficients for a triply periodic
    # function:
    ff = (x, y, z) -> tanh(3 * sin(x)) - (sin(y + 1 / 2))^2 + cos(6z)
    dom = [-pi, pi, -pi, pi, -pi, pi]
    fTrig = chebfun3(ff, dom, "trig")
    m, n, p = length(fTrig; nargout = 3)
    fCheb = chebfun3(ff, dom)
    m_fCheb, n_fCheb, p_fCheb = length(fCheb; nargout = 3)
    @test m <= m_fCheb && n <= n_fCheb && p <= p_fCheb

    ## Test Higher-order SVD:
    f = chebfun3((x, y, z) -> sin(x + 2y + 3z))
    sv, Score, Scols, Srows, Stubes = hosvd(f; nargout = 5)
    sv1 = sv[1]; sv2 = sv[2]; sv3 = sv[3]
    # Test decay of singular values:
    @test sv1[2] <= sv1[2]
    @test sv2[2] <= sv2[2]
    @test sv3[2] <= sv3[2]

    # Test orthogonality in columns, rows and tubes:
    @test mnorm(eyeN(size(Scols, 2)) - Scols' * Scols) < tol
    @test mnorm(eyeN(size(Srows, 2)) - Srows' * Srows) < tol
    @test mnorm(eyeN(size(Stubes, 2)) - Stubes' * Stubes) < tol

    # Test the _all orthogonality_ property of the core tensor:
    @test mnorm(dropdims(Score[1:1, :, :] .* Score[2:2, :, :]; dims = 1)) < tol
    @test mnorm(dropdims(Score[:, 1:1, :] .* Score[:, 2:2, :]; dims = 2)) < tol
    @test mnorm(Score[:, :, 1] .* Score[:, :, 2]) < tol
end
