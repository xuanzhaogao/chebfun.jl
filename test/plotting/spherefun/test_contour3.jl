# Port of tests/spherefun/test_contour3.m.
using Chebfun, Test, LinearAlgebra, Random
include("../setup.jl")
@testset "spherefun/contour3" begin
    f = spherefun_sphharm(4, 3)
    pass = try
        contour3(f)
        contour3(f, 5)
        contour3(f, [0.3, 0.3])
        contour3(f, "numpts", 100)
        true
    catch err
        @info "spherefun/contour3" err
        false
    end
    @test pass
end
