# Port of tests/misc/test_conformal.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "misc/conformal" begin
    pref = chebfunpref()

    # Save the current warning state and then clear it
    lastmsg, lastid = lastwarn()
    lastwarn("")

    circle = chebfun(x -> exp(pi * 1im * x), "trig")
    C = real(circle) + 0.8im * imag(circle)

    # compare the two algorithms on a simple problem
    ctr = 0.1 + 0.1im
    f, finv = conformal(C, ctr)
    f2, f2inv = conformal(C, ctr, "poly")
    z = 0.2 - 0.1im
    err = abs(f(z) - f2(z))
    errinv = abs(finv(z) - f2inv(z))
    @test (err < 1e-4) && (errinv < 1e-4)

    # snowflake
    C = chebfun(t -> exp(pi * 1im * t) * (1 + 0.2 * cos(6 * pi * t)), "trig")
    f, finv = conformal(C)
    Z = 0.5 .* exp.(1im * pi .* collect(1:100) ./ 100)
    err = norm(Z - finv(f(Z)))
    @test err < 1e-4

    # tanh function
    ff = z -> atanh(2 * z) / 1.2
    ffinv = w -> tanh(1.2 * w) / 2
    C = ffinv(circle)
    f, finv = conformal(C)
    z = -0.1im
    @test abs(f(z) - ff(z)) < 1e-4
    w = 0.2
    @test abs(finv(w) - ffinv(w)) < 1e-4
end
