# Port of tests/spherefunv/test_plotting.m
using Chebfun, Test, LinearAlgebra, Random
using Chebfun: quiver
@testset "spherefunv/plotting" begin
    # Check that the basic plotting commands run.
    F = grad(spherefun((x, y, z) -> x * cos(y * z)))
    pass = try
        quiver(F)
        quiver3(F)
        true
    catch
        false
    end
    @test pass

    # (Not in MATLAB: the arrows are at the 10*4^4 + 2 icosahedral nodes on
    # the unit sphere, with the values of the components there.)
    data = quiverData(F)
    @test length(data.x) == 2562
    @test maximum(abs.(data.x .^ 2 .+ data.y .^ 2 .+ data.z .^ 2 .- 1)) < 1e-14
    @test data.u == feval(F.components[1], data.x, data.y, data.z)
    @test data.w == feval(F.components[3], data.x, data.y, data.z)
end
