# Port of the returned-value checks in tests/cheb/test_gallery2.m.
using Chebfun, Test, Random
using Chebfun: ChebfunError

@testset "gallery2" begin
    for name in ("airyreal", "airycomplex", "challenge", "bump", "peaks",
                 "rosenbrock", "smokering", "waffle")
        @testset "$name" begin
            f, fa = cheb.gallery2(name; nargout=2)
            @test f isa ChebFun2 && (applicable(fa, 0.0, 0.0) || applicable(fa, 0.0im))
        end
    end
    Random.seed!(1)
    f, fa = cheb.gallery2(; nargout=2)
    @test f isa ChebFun2 && (applicable(fa, 0.0, 0.0) || applicable(fa, 0.0im))
    @test try
        cheb.gallery2("asdfasdfasdfasdf"; nargout=2)
        false
    catch err
        err isa ChebfunError &&
            lowercase(err.identifier) == "cheb:gallery2:unknown:unknownfunction"
    end
end
