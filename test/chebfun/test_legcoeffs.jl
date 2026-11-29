# Port of tests/chebfun/test_legcoeffs.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun/legcoeffs" begin
    pref = chebfunpref()

    # Check coefficients of Legendre polynomials.
    # needs struct: scalar vscale
    @test_broken begin
        Q = legpoly(0:4)
        norm(legcoeffs(Q) - I(5)) < 10 * vscale(Q) * eps()
    end

    # Check coefficients of a linear combination of Legendre polynomials.
    # needs arith: mtimes(::ChebFun, ::Vector)
    @test_broken begin
        Q = legpoly(0:9)
        v = collect(1.0:10.0)
        Qv = Q * v
        norm(vec(legcoeffs(Qv)) - v, Inf) < 10 * vscale(Qv) * eps()
    end

    # Check a less trivial smooth example.
    f = chebfun(x -> [sin(x - 0.3), cos(x - 0.3)])
    c = legcoeffs(f, 5)
    c_exact = [-0.2486716793299505096289379 0.8038879363274420091869815;
               0.8631522851187122776801783 0.2670042907205986623437124;
               0.0916630569532407635738723 -0.2963217439563513424659842;
               -0.0602302090841307493414730 -0.0186313869912884662151106;
               -0.0026889804057628215030252 0.0086927426357443276344859]
    # needs struct: scalar vscale
    @test_broken norm(vec(c) - vec(c_exact), Inf) < 10 * vscale(f) * eps()

    # Check some piecewise examples.
    f = chebfun(x -> abs(x - 0.3), [-1, 0.3, 1])
    c = legcoeffs(f, 5)
    c_exact = [0.5450000000,
               -0.4365000000,
               0.5175625000,
               0.2173762500,
               -0.0574494375]
    @test norm(vec(c) - c_exact, Inf) < 10 * vscale(f) * eps()

    f = chebfun(x -> [abs(x - 0.3)^3, exp(x)], [-1, -0.5, 0.3, 0.5, 1])
    c = legcoeffs(f, 5)
    c_exact = [0.38702500000000000000000 1.175201193643801456882382;
               -0.71513550000000000000000 1.103638323514326964786571;
               0.78877862500000000000000 0.357814350647372460479053;
               -0.24012341250000000000000 0.070455633668489027815297;
               0.09643353890625000000000 0.009965128148869178524617]
    # needs struct: scalar vscale
    @test_broken norm(vec(c) - vec(c_exact), Inf) < 10 * vscale(f) * eps()

    # Check operation for row CHEBFUNs.
    # needs struct: transpose, scalar vscale
    @test_broken begin
        c = legcoeffs(transpose(f), 5)
        norm(vec(c) - vec(c_exact), Inf) < 10 * vscale(f) * eps()
    end
end
