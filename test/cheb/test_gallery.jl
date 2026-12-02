# Port of the returned-value checks in tests/cheb/test_gallery.m.
using Chebfun, Test, Random
using Chebfun: ChebfunError

@testset "gallery" begin
    for name in ("airy", "bessel", "blasius", "bump", "chirp", "daubechies", "erf",
                 "fishfillet", "gamma", "gaussian", "jitter", "kahaner", "motto",
                 "random", "rose", "runge", "seismograph", "Si", "sinefun1",
                 "sinefun2", "spikycomb", "stegosaurus", "vandercheb",
                 "vandermonde", "wiggly", "wild", "zigzag")
        @testset "$name" begin
            if name == "blasius" && !isdefined(Chebfun, :chebop)
                @test_broken cheb.gallery(name; nargout=2)[1] isa ChebFun # needs chebop
            else
                @test cheb.gallery(name; nargout=2)[1] isa Union{ChebFun,Quasimatrix}
            end
        end
    end
    Random.seed!(1)
    @test cheb.gallery(; nargout=2)[1] isa Union{ChebFun,Quasimatrix}
    @test try
        cheb.gallery("asdfasdfasdfasdf"; nargout=2)
        false
    catch err
        err isa ChebfunError &&
            lowercase(err.identifier) == "cheb:gallery:unknown:unknownfunction"
    end
end
