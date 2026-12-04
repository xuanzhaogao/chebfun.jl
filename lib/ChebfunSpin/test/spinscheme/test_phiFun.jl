# Port of tests/spinscheme/test_phiFun.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test

@testset "spinscheme/phiFun" begin
    tol = 1e-12
    phi0ex = z -> exp.(z)
    phi1ex = z -> (exp.(z) .- 1) ./ z
    phi2ex = z -> (exp.(z) .- z .- 1) ./ z.^2
    phi3ex = z -> (exp.(z) .- z.^2 ./ 2 .- z .- 1) ./ z.^3

    x = [-10:-1; 1:10]
    zz = transpose(x) .+ im .* x
    for (l, exact) in enumerate((phi0ex, phi1ex, phi2ex, phi3ex))
        phi = expinteg_phiFun(l - 1)
        @test maximum(abs, phi(zz) - exact(zz)) < tol
    end
end

@testset "spinscheme/phiFun index range" begin
    # MATLAB R2025a at z = -5.
    @test expinteg_phiFun(3.0)(-5.0) ≈ 0.067946096424007313 rtol=10eps()
    @test expinteg_phiFun(22)(-5.0) ≈ 7.2981181964158253e-22 rtol=10eps()
    @test expinteg_phiFun(172)(-5.0) ≈ 6.4056072669472087e-136 rtol=10eps()
end

@testset "spinscheme/gammaFun index range" begin
    # MATLAB R2025a at z = -5.
    @test expinteg_gammaFun(3.0, 5.0)(-5.0) ≈ 1.7170666666669852 rtol=10eps()
    @test expinteg_gammaFun(3, 10^8)(-5.0) ≈ 3.333333213333334e22 rtol=10eps()
end
