# Port of tests/spinscheme/test_phiFun.m
using Chebfun, Test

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
