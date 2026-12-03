# Port of tests/cheb/test_galleryball.m.
using Chebfun, Test

@testset "galleryball" begin
    for name in ("deathstar", "gaussian", "helmholtz", "moire", "peaks",
                 "roundpeg", "solharm", "stripes", "wave")
        @testset "$name" begin
            @test cheb.galleryball(name) isa BallFun
        end
    end
end
