# Port of tests/spherefun/test_partitionCombine.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra, Random
using ChebfunCore: ChebfunError
@testset "spherefun/partitionCombine" begin
    tol = 1e3 * chebfunpref().cheb2Prefs.chebfun2eps

    # Empty spherefuns:
    f = spherefun()
    feven, fodd = partition(f)
    @test isempty(feven) & isempty(fodd)
    feven = spherefun()
    fodd = spherefun()
    f = combine(feven, fodd)
    @test isempty(f)

    f = spherefun((x, y, z) -> sin(pi * x * y))  # Strictly even/pi-periodic
    feven, fodd = partition(f)
    @test isequal(feven, f)
    @test isempty(fodd)

    f = spherefun((x, y, z) -> sin(pi * x * z))  # Strictly odd/anti-periodic
    feven, fodd = partition(f)
    @test isequal(fodd, f)
    @test isempty(feven)

    fe = (x, y, z) -> sin(pi * x * y)  # Strictly even/pi-periodic
    fo = (x, y, z) -> sin(pi * x * z)  # Strictly odd/anti-periodic
    f = spherefun((x, y, z) -> fe(x, y, z) + fo(x, y, z))
    feven, fodd = partition(f)
    @test norm(spherefun(fe) - feven) < tol
    @test norm(spherefun(fo) - fodd) < tol

    feven = spherefun((x, y, z) -> sin(pi * x * y))  # Strictly even/pi-periodic
    fodd = spherefun()
    f = combine(feven, fodd)
    @test norm(feven - f) < tol

    feven = spherefun()
    fodd = spherefun((x, y, z) -> sin(pi * x * z))  # Strictly odd/anti-periodic
    f = combine(feven, fodd)
    @test norm(fodd - f) < tol

    fe = (x, y, z) -> sin(pi * x * y)  # Strictly even/pi-periodic
    fo = (x, y, z) -> sin(pi * x * z)  # Strictly odd/anti-periodic
    fcombine = spherefun((x, y, z) -> fe(x, y, z) + fo(x, y, z))
    f = combine(spherefun(fe), spherefun(fo))
    @test norm(fcombine - f) < tol

    pass12 = try
        f = spherefun((x, y, z) -> sin(pi * x * y) + sin(pi * x * z))
        g = combine(f, f)
        false
    catch ME
        ME isa ChebfunError && ME.identifier == "CHEBFUN:SPHEREFUN:combine:parity"
    end
    @test pass12
end
