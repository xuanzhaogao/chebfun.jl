# Port of tests/adchebfun/test_deflationFun.m
using Chebfun, Test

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

    if hasmethod(deflationFun, Tuple{ChebFun,ChebFun,Any,Any,Any,Any})
        # Call the ADCHEBFUN testUnary() method to do the tests.
        pass = adchebfun_testUnary(funcList)
        for k in axes(pass, 2), j in axes(pass, 1)
            @test pass[j, k] == 1
        end
    else
        # The value test (row 1 of testUnary) evaluates the functions on
        # CHEBFUNs: needs chebop (ode group): chebfun/deflationFun
        @test_broken hasmethod(deflationFun, Tuple{ChebFun,ChebFun,Any,Any,Any,Any})
        # Rows 2 and 3 of testUnary (Taylor testing and linearity) only need
        # ADCHEBFUN objects:
        tol = 1e-2
        for f in funcList
            order1, order2 = adchebfun_taylorTesting(f)
            @test (Chebfun.mmaximum(abs.(order1 .- 1)) < tol) &
                  (Chebfun.mmaximum(abs.(order2 .- 2)) < tol)
            seedRNG(6179)
            u = plus(mtimes(0.1, chebfun(rand(8, 1))), 0.5)
            @test isLinear(f(adchebfun(u))) == false
        end
    end
end
