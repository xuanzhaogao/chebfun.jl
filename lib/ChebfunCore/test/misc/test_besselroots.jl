# Port of tests/misc/test_besselroots.m
using ChebfunCore, Test, LinearAlgebra
using SpecialFunctions: besselj

@testset "misc/besselroots" begin
    # Check residual with besselj.
    res = v -> norm(besselj.(v, besselroots(v, 30)), Inf)

    @test res(0) < 1e-12
    @test res(-1) < 1e-10
    @test res(2.5) < 1e-10
    @test res(4) < 1e-10

    # We expect less accuracy in the first few roots in these cases.
    r = besselj.(6, besselroots(6, 30))
    @test (norm(r[1:6], Inf) < 1e-2) && (norm(r[7:end], Inf) < 1e-8)
    r = besselj.(7, besselroots(7, 30))
    @test (norm(r[1:6], Inf) < 1e-2) && (norm(r[7:end], Inf) < 1e-8)
end
