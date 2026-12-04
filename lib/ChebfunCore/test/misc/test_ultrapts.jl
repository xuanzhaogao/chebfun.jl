# Port of tests/misc/test_ultrapts.m
# (MATLAB returns w as a 1 x n row vector; the Julia port returns a Vector, so
# MATLAB's `w*x` is `dot(w, x)` and the size check on w is `size(w) == (n,)`.)
using ChebfunCore, Test, LinearAlgebra, SpecialFunctions

@testset "misc/ultrapts" begin
    # Choose a tolerance:
    tol = 1e-14

    # Test a small n (using REC)
    n = 42
    lambda = 0.3
    x = ultrapts(n, lambda)
    @test size(x) == (n,)
    x, w, v = ultrapts(n, lambda; nargout = 3)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(dot(w, x)) < tol && abs(dot(w, x .^ 2) - 0.8843414686338345) < tol
    @test abs(x[37] - 9.131896381993957E-01) < tol
    @test abs(w[37] - 4.332670514309510E-02) < tol
    @test abs(v[37] - 3.115587460502451E-01) < tol

    # Test on [0, 10]:
    x, w, v = ultrapts(n, lambda, [0, 10]; nargout = 3)
    @test abs(dot(w, x) - 30.1957169274024) < 31 * tol && abs(dot(w, x .^ 2) - 209.0472710358626) < 300 * tol
    @test abs(x[38] - 9.704505777068543E+00) < tol
    @test abs(w[38] - 1.018229378664342E-01) < tol
    @test abs(v[38] + 2.449177929215358E-01) < tol

    # Test a larger n
    lambda = 0.8
    n = 251
    x = ultrapts(n, lambda)
    @test size(x) == (n,)
    x, w, v = ultrapts(n, lambda; nargout = 3)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(dot(w, x)) < tol && abs(dot(w, x .^ 2) - 0.4744211549960596) < tol
    @test abs(x[37] + 8.958806879214126E-01) < tol
    @test abs(w[37] - 3.406945649865882E-03) < tol
    @test abs(v[37] - 2.321704534650446E-01) < tol

    # Test on [0, 10]:
    x, w, v = ultrapts(n, lambda, [0, 10]; nargout = 3)
    @test abs(dot(w, x) - 112.1472319135050) < 100 * tol && abs(dot(w, x .^ 2) - 716.4962038918374) < 100 * tol
    @test abs(x[38] - 5.486606034997460E-01) < tol
    @test abs(w[38] - 4.655102134393607E-02) < tol
    @test abs(v[38] + 2.427562206703888E-01) < tol

    # Test a larger n with a larger lambda
    lambda = 7
    n = 551
    x = ultrapts(n, lambda, "asy")
    @test size(x) == (n,)
    x, w, v = ultrapts(n, lambda, "asy"; nargout = 3)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(dot(w, x)) < tol && abs(dot(w, x .^ 2) - (429 / 32768) * pi) < tol
    @test abs(x[37] + 9.748144265829347E-01) < tol
    @test abs(w[37] - 4.244751593204416E-12) < tol
    @test abs(v[37] - 6.123401324799126E-06) < tol

    # Test a larger n with a larger lambda
    lambda = 25.5
    n = 5000
    x = ultrapts(n, lambda, "asy")
    @test size(x) == (n,)
    x, w, v = ultrapts(n, lambda, "asy"; nargout = 3)
    @test size(x) == (n,) && size(w) == (n,) && size(v) == (n,)
    @test abs(dot(w, x)) < tol && abs(dot(w, x .^ 2) - 281474976710656 / 42710983650155457) < tol
    @test abs(sum(w) - 281474976710656 / 805867616040669) < tol

    # Test n = 1:
    lambda = 0.6
    x, w = ultrapts(1, lambda; nargout = 2)
    @test x[1] == 0
    @test abs(w[1] - 1.887181162535959) < tol
    x, w = ultrapts(1, lambda, [-10, 3]; nargout = 2)
    @test abs((x[1] + 10) + (x[1] - 3)) < tol      # midpoint
    @test abs(dot(w, x) + 62.42774750787926) < 2 * tol

    # Test n = 2:
    x, w = ultrapts(2, lambda; nargout = 2)
    @test all(abs.(x .- [-sqrt(5) / 4; sqrt(5) / 4]) .< tol)
    @test all(abs.(w .- [0.5 * gamma(lambda + 0.5) * sqrt(pi) / gamma(lambda + 1),
                         0.5 * gamma(lambda + 0.5) * sqrt(pi) / gamma(lambda + 1)]) .< tol)
    x, w = ultrapts(2, lambda, [-10, 3]; nargout = 2)
    @test abs(sum(w) - 17.83649928796550) < tol
    @test abs(dot(w, x) + 62.42774750787926) < 10 * tol
    @test abs(dot(w, x .^ 2) - 453.9946459389969) < 100 * tol
    @test abs(dot(w, x .^ 3) + 3237.463968416426) < 100 * tol
end
