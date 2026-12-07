using ChebfunCore, Chebfun1D, Test

@testset "chebfun/numeric accessors" begin
    data = [1.0 2.0; 3.0 4.0; 5.0 6.0]
    f = chebfun(data, [-1, 1], "coeffs")
    f[-1] = [7.0 8.0]
    expected_points = [7.0 8.0; 9.0 12.0]

    @test breakpoints(f) == [-1.0, 1.0]
    @test breakpoints(f, 2) == breakpoints(f)
    @test pointvalues(f) == expected_points
    @test pointvalues(f, 2) == expected_points[:, 2:2]
    @test coefficients(f, 1) == data
    @test coefficients(f, 1, 2) == data[:, 2:2]
    @test ncoefficients(f, 1) == 3
    @test ncoefficients(f, 1, 2) == 3

    breakpoints(f)[1] = 0
    pointvalues(f)[1, 1] = 0
    coefficients(f, 1)[1, 1] = 0
    coefficients(f, 1, 2)[1, 1] = 0
    @test breakpoints(f) == [-1.0, 1.0]
    @test pointvalues(f) == expected_points
    @test coefficients(f, 1) == data

    fourier = reshape([0.5, 0.0, 0.5], :, 1)
    periodic = chebfun(fourier, "periodic", "coeffs")
    @test coefficients(periodic, 1) == fourier

    first_column = chebfun(identity, [-1, 0, 1])
    q = quasimatrix([first_column, periodic])
    @test breakpoints(q) == [[-1.0, 0.0, 1.0], [-1.0, 1.0]]
    @test breakpoints(q, 1) == breakpoints(first_column)
    @test pointvalues(q) == [pointvalues(first_column), pointvalues(periodic)]
    @test pointvalues(q, 1) == pointvalues(first_column)
    @test coefficients(q, 2, 1) == coefficients(first_column, 2)
    @test coefficients(q, 1, 2) == fourier
    @test ncoefficients(q, 1, 2) == 3

    @test isempty(breakpoints(chebfun()))
    @test size(pointvalues(chebfun())) == (0, 0)
    @test_throws BoundsError breakpoints(f, 3)
    @test_throws BoundsError pointvalues(f, 3)
    @test_throws BoundsError coefficients(f, 2)
    @test_throws BoundsError ncoefficients(f, 1, 3)
    @test_throws BoundsError coefficients(q, 2, 2)
end
