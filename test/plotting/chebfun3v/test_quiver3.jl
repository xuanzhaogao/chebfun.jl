# Port of tests/chebfun3v/test_quiver3.m
using Chebfun, Test, LinearAlgebra
include("../setup.jl")

@testset "chebfun3v/quiver3" begin
    # Check that the quiver3 command does not crash in Chebfun3v.  (The
    # MATLAB test also checks the graphics `hold` state; the Julia quiver3
    # returns the plotting data only, so that part is skipped.)
    F = chebfun3v((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z)
    pass = try
        xx, yy, zz, v1, v2, v3 = quiver3Data(F)
        size(xx) == (7, 7, 7) && size(v1) == (7, 7, 7)
    catch
        false
    end
    @test pass
end
