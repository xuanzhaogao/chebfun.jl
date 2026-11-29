# Port of tests/spherefun/test_contour3.m (plot data only: contour3Data
# computes the data that MATLAB's contour3 plots).
using Chebfun, Test, LinearAlgebra, Random
@testset "spherefun/contour3" begin
    f = spherefun_sphharm(4, 3)
    pass = try
        contour3Data(f)
        contour3Data(f, 5)
        contour3Data(f, [0.3, 0.3])
        contour3Data(f, "numpts", 100)
        true
    catch err
        @info "spherefun/contour3" err
        false
    end
    @test pass
end
