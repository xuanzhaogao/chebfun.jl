# Port of tests/adchebfun/test_deflationFun.m
using Chebfun, Test, LinearAlgebra

@testset "adchebfun/deflationFun" begin
    # An operator to test and a function to deflate
    x = chebfun(x -> x)
    Nop = u -> diff(u, 2) + sin(u)
    r = sin(x)
    # L2 deflation
    defFun1 = u -> deflationFun(Nop(u), u, r, 2, 0.5, "L2")
    defFun2 = u -> deflationFun(Nop(u), u, [r exp(r)], 2, 0.5, "L2")
    defFun3 = u -> deflationFun(Nop(u), u, [r exp(r) sin(r)], 2, 0.5, "L2")
    defFun4 = u -> deflationFun(Nop(u), u, [r exp(r) sin(r)], 3, 2, "L2")
    defFun5 = u -> deflationFun(Nop(u), u, [r exp(r)], 1, 0, "L2")
    defFun6 = u -> deflationFun(Nop(u), u, [r exp(r)], 1, 4, "L2")
    # H1 deflation
    defFun7 = u -> deflationFun(Nop(u), u, r, 2, 0.5, "H1")
    defFun8 = u -> deflationFun(Nop(u), u, [r exp(r)], 2, 0.5, "H1")
    defFun9 = u -> deflationFun(Nop(u), u, [r exp(r) sin(r)], 2, 0.5, "H1")
    defFun10 = u -> deflationFun(Nop(u), u, [r exp(r) sin(r)], 3, 2, "H1")
    defFun11 = u -> deflationFun(Nop(u), u, [r exp(r)], 1, 0, "H1")
    defFun12 = u -> deflationFun(Nop(u), u, [r exp(r)], 1, 4, "H1")
    funcList = [defFun1, defFun2, defFun3, defFun4, defFun5, defFun6,
                defFun7, defFun8, defFun9, defFun10, defFun11, defFun12]

    # MATLAB valueTesting uses seedRNG(6179). Its draws keep the absolute
    # tolerance meaningful when the deflation factor amplifies roundoff.
    draws = reinterpret(Float64, UInt64[
        0x3fd5a71ee44023cc, 0x3fc518ab622d3e54, 0x3fe770d4bbb1fbc6, 0x3fad6724609142d0,
        0x3fbc661cc92d0f88, 0x3fef73fbefa65690, 0x3fc5c5c5a981e770, 0x3fcfc97883ace574,
    ])
    u = 0.1 * chebfun(draws) + 0.5
    v = adchebfun(u)
    tol = 1e-2
    for f in funcList
        fv = f(v)
        @test norm(f(u) - fv.func, Inf) < 50 * eps()
        order1, order2 = adchebfun_taylorTesting(f)
        @test (Chebfun.mmaximum(abs.(order1 .- 1)) < tol) &
              (Chebfun.mmaximum(abs.(order2 .- 2)) < tol)
        @test !isLinear(fv)
    end
end
