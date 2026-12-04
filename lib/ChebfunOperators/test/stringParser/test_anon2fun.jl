# Julia-specific: evaluation of the anonymous function strings returned by
# stringParser.str2anon (MATLAB: eval(anFun)), as used by chebop("u'' + u").
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "stringParser/anon2fun" begin
    x = chebfun(x -> x)
    u = chebfun(x -> cos(x))
    v = chebfun(x -> exp(x))

    # @(x,u) diff(u,2)+sin(x).*u-1
    f = stringParser_str2fun("u'' + sin(x)*u = 1")
    @test ChebfunOperators._treeVar_nargin(f) == 2
    @test norm(f(x, u) - (diff(u, 2) + sin(x) .* u - 1)) < 10 * eps()

    # @(u) feval(u,0)-1
    f = stringParser_str2fun("u(0) = 1")
    @test ChebfunOperators._treeVar_nargin(f) == 1
    @test f(u) == feval(u, 0) - 1

    # @(u,v,w) [u-1;v;w-3] (a vertical concatenation)
    f = stringParser_str2fun("u = 1,v = 0,w = 3")
    out = f(1.0, 2.0, 5.0)
    @test out == [0.0, 2.0, 2.0]

    # Powers, unary minus, exponents and pi
    f = stringParser_str2fun("-u^2 + 1e-2*u' - pi")
    @test norm(f(u) - (-(u .^ 2) + 1e-2 .* diff(u) - pi)) < 10 * eps()

    # Fredholm operator with a kernel
    f = stringParser_anon2fun("@(x,u) fred(@(x,y)sin(x-y),u)")
    @test norm(f(x, u) - fred((s, t) -> sin(s - t), u)) < 1e-14

    # String arguments
    f = stringParser_anon2fun("@(u) feval(u,0,'left')")
    @test f(u) == feval(u, 0, "left")

    # Evaluation with ADCHEBFUNs (linearization) and TREEVARs (order detection)
    f = stringParser_str2fun("u'' + u^2 = x")
    w = f(x, adchebfun(u))
    @test w isa ADChebfun
    @test norm(w.func - (diff(u, 2) + u .^ 2 - x)) < 10 * eps()
    @test isLinear(w) == false
    fl = stringParser_str2fun("u'' + x*u")
    @test isLinear(fl(x, adchebfun(u)))
    anonFun, idx, domOut, coeffs, diffOrders = treeVar_toFirstOrder(f, 0, [-1, 1])
    @test diffOrders == [2]
    @test norm(anonFun(0.5, [2.0, 1.0]) - [1.0; 0.5 - 4.0]) < 10 * eps()
end
