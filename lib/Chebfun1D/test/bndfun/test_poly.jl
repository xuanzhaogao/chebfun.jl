# Port of tests/bndfun/test_poly.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra
using ChebfunCore: MStruct, poly
using Base: get

@testset "bndfun/poly" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    # Set the domain
    dom = [-2.0, 7.0]

    # Check a few simple examples.

    f = bndfun(x -> 0.0, MStruct(domain = dom), pref)
    p = poly(f)
    @test norm(p, Inf) <= vsm(f) * eps()

    f = bndfun(x -> 3.0, MStruct(domain = dom), pref)
    p = poly(f)
    @test norm(p .- 3, Inf) < vsm(f) * eps()

    f = bndfun(x -> 6.4 * x - 3im, MStruct(domain = dom), pref)
    p = poly(f)
    @test norm(p .- [6.4 (-3im)], Inf) < vsm(f) * eps()

    f = bndfun(x -> 2im * x^5 - 3.2 * x^4 + 2 * x^2 - (1.2 + 3im), MStruct(domain = dom), pref)
    p = poly(f)
    @test norm(p .- [2im (-3.2) 0 2 0 -(1.2 + 3im)], Inf) < vsm(f) * eps()

    # Verify operation for array-valued bndfun objects.

    f = bndfun(x -> [3.0, 6.4 * x - 3im, 4 * x^2 - 2im * x + 3.7], MStruct(domain = dom), pref)
    p = poly(f)
    p_exact = [0 0 3
               0 6.4 (-3im)
               4 (-2im) 3.7]
    @test norm(vec(p) - vec(p_exact), Inf) < vsm(f) * eps()
end
