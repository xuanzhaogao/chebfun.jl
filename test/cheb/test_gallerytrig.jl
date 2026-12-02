# Port of the returned-value checks in tests/cheb/test_gallerytrig.m.
using Chebfun, Test, Random
using Chebfun: ChebfunError

@testset "gallerytrig" begin
    for name in ("AMsignal", "FMsignal", "gibbs", "gibbsinterp", "noisyfun",
                 "random", "sinefun1", "sinefun2", "starburst", "tsunami",
                 "wavepacket", "weierstrass")
        @testset "$name" begin
            if name == "tsunami" && !isdefined(Chebfun, :chebop)
                @test_broken cheb.gallerytrig(name; nargout=2)[1] isa ChebFun # needs chebop
            else
                @test cheb.gallerytrig(name; nargout=2)[1] isa ChebFun
            end
        end
    end
    Random.seed!(1)
    @test cheb.gallerytrig(; nargout=2)[1] isa ChebFun
    @test try
        cheb.gallerytrig("asdfasdfasdfasdf"; nargout=2)
        false
    catch err
        err isa ChebfunError &&
            lowercase(err.identifier) == "cheb:gallerytrig:unknown:unknownfunction"
    end
end
