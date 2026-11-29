# Port of tests/diskfunv/test_plotting.m (plot data only, no graphics)
using Chebfun, Test
@testset "diskfunv/plotting" begin
    if isdefined(Chebfun, :ultraS_multmat)
        F = grad(diskfun((x, y) -> x * cos(y)))
        pass = try
            d = quiverData(F)
            d isa Chebfun.MStruct
        catch
            false
        end
        @test pass
    else
        @test_broken false  # needs linop: ultraS_multmat (diskfun diff)
    end
end
