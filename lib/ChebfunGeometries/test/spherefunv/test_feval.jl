# Port of tests/spherefunv/test_feval.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: mnorm, ChebfunError
@testset "spherefunv/feval" begin
    # Test spherefunv feval.
    tol = 1000 * chebfunpref().cheb2Prefs.chebfun2eps

    # MATLAB's random draws after rng(9) (rand(1, 3), rand(10, 3), rand,
    # rand, rand(10, 1), rand(10, 1)), as IEEE bit patterns.
    hex(v) = [reinterpret(Float64, u) for u in v]
    rand13 = permutedims(hex([0x3f853f0b5d4d5140, 0x3fe00f5b4dff1c07, 0x3fdfbabfe80f72c0]))
    rand103 = reshape(hex([
        0x3fc12153750f4138, 0x3fc230b230369124, 0x3fcbf9bb0e091918, 0x3fdac8d68919a7a8,
        0x3fcfc1c77237c28c, 0x3fb584eeecab18c8, 0x3fd61ca653f50d6c, 0x3fc558ed650d24bc,
        0x3fec1d27f17eed0e, 0x3fee6e4c1ef04a32, 0x3fa3d6d3bdf223f0, 0x3fe65f1676ce62b7,
        0x3fe2540c648aace3, 0x3fecbc796c8b4569, 0x3fe5573c83cda064, 0x3fe187e31a36543a,
        0x3fe67a4913c5f23e, 0x3fd8bc0abd09520c, 0x3fe638d776426d34, 0x3fea6556be8eeaf9,
        0x3fddcd83261ec1f6, 0x3fee18c6a58036e0, 0x3fe9b83c775651a5, 0x3fef77add06af706,
        0x3fc5b6a41144e0d8, 0x3fe0acb9d8454b2b, 0x3fee41adbdf6c35f, 0x3fe4c90914d67e78,
        0x3feb8bef63b36dc6, 0x3fef112ba7ec252c]), 10, 3)
    rand1a = reinterpret(Float64, 0x3fc7bfd47ab6ce94)
    rand1b = reinterpret(Float64, 0x3fcf1e6a194eda88)
    rand10a = hex([0x3febf2e6532d618d, 0x3fed0039342fd222, 0x3fe843d032522fbb,
                   0x3fd633a44098995e, 0x3fddaa8d8147d2cc, 0x3fe3898671bd5378,
                   0x3fdfc31464c0076e, 0x3fde9720511f0b3e, 0x3fdbe0240730fe88,
                   0x3febda627fea3573])
    rand10b = hex([0x3fc7fb5e3ee034d4, 0x3fe6016d19923537, 0x3fe6834f9d284899,
                   0x3fed9b3d31445ac3, 0x3fa4336bff294700, 0x3fe4b52e1c2be14f,
                   0x3fe46af030ae3266, 0x3fdd8c745a3ce1f0, 0x3fab2a9ad9d195a0,
                   0x3fa3bf916b1e22a0])

    # feval in Cartesian coordinates at one point
    f = (x, y, z) -> sin(x + y * z) + 1
    g = (x, y, z) -> cos(x + y * z) + 1
    h = (x, y, z) -> z * (x + y * z) + 1
    u = spherefunv(f, g, h)
    uexact = (x, y, z) -> [f.(x, y, z) g.(x, y, z) h.(x, y, z)]
    x = rand13
    x = x / sqrt(sum(x .^ 2))
    y = x[1, 2]
    z = x[1, 3]
    x = x[1, 1]
    @test mnorm(u(x, y, z) - permutedims(uexact(x, y, z)), Inf) < tol

    # feval in Cartesian coordinates at a vector of points
    x = rand103
    nrm = sqrt.(vec(sum(x .^ 2, dims = 2)))
    y = x[:, 2] ./ nrm
    z = x[:, 3] ./ nrm
    x = x[:, 1] ./ nrm
    @test mnorm(u(x, y, z) - permutedims(uexact(x, y, z)), Inf) < tol

    # feval in spherical coordinates at one point
    f = (x, y, z) -> sin(x + y * z) + 1
    g = (x, y, z) -> cos(x + y * z) + 1
    h = (x, y, z) -> z * (x + y * z) + 1
    u = spherefunv(f, g, h)
    redefine_function_handle(f) = (lam, th) -> spherefun_sphf2cartf(f, lam, th, 0)
    f = redefine_function_handle(f)
    g = redefine_function_handle(g)
    h = redefine_function_handle(h)
    uexact = (lam, th) -> [f.(lam, th) g.(lam, th) h.(lam, th)]
    lambda = rand1a
    theta = rand1b
    @test mnorm(u(theta, lambda) - permutedims(uexact(theta, lambda)), Inf) < tol

    # feval in spherical coordinates at a vector of points
    lambda = rand10a
    theta = rand10b
    @test mnorm(u(theta, lambda) - permutedims(uexact(theta, lambda)), Inf) < tol

    # Check for the appropriate error flag.
    err = try
        u(1, 1, 1)
        nothing
    catch ME
        ME
    end
    @test err isa ChebfunError && err.identifier == "CHEBFUN:SPHEREFUN:FEVAL:pointsNotOnSphere"
end
