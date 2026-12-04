# Port of tests/diskfun/test_partitionCombine.m
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, LinearAlgebra
@testset "diskfun/partitionCombine" begin
    tol = 1e3 * chebfunpref().cheb2Prefs.chebfun2eps
    # Check that partitioning an empty diskfun gives two empty diskfuns
    f = diskfun()
    feven, fodd = partition(f)
    @test isempty(feven) & isempty(fodd)
    feven = diskfun()
    fodd = diskfun()
    f = combine(feven, fodd)
    @test isempty(f)
    # Check that an even diskfun is partitioned correctly.
    f = diskfun((x, y) -> sin(pi * x * y))  # Strictly even/pi-periodic
    feven, fodd = partition(f)
    @test isequal(feven, f)
    @test isempty(fodd)
    # Check that odd diskfun is partitioned correctly.
    f = diskfun((x, y) -> sin(pi * x))  # Strictly odd/anti-periodic
    feven, fodd = partition(f)
    @test isequal(fodd, f)
    @test isempty(feven)
    # Check that the even and odd terms are partitioned correctly
    fe = (x, y) -> sin(pi * x * y)  # Strictly even/pi-periodic
    fo = (x, y) -> sin(pi * x)  # Strictly odd/anti-periodic
    f = diskfun((x, y) -> fe(x, y) + fo(x, y))
    feven, fodd = partition(f)
    @test norm(diskfun(fe) - feven) < tol
    @test norm(diskfun(fo) - fodd) < tol
    # Check that combine puts an even diskfun and empty spherfun back
    # together.
    feven = diskfun((x, y) -> sin(pi * x * y))  # Strictly even/pi-periodic
    fodd = diskfun()
    f = combine(feven, fodd)
    @test norm(feven - f) < tol
    # Check that combine puts an even diskfun and empty spherfun back
    # together.
    feven = diskfun()
    fodd = diskfun((x, y) -> sin(pi * x))  # Strictly odd/anti-periodic
    f = combine(feven, fodd)
    @test norm(fodd - f) < tol
    # Check that combine puts non-empty odd and even diskfuns back together.
    fe = (x, y) -> sin(pi * x * y)  # Strictly even/pi-periodic
    fo = (x, y) -> sin(pi * x)  # Strictly odd/anti-periodic
    fcombine = diskfun((x, y) -> fe(x, y) + fo(x, y))
    f = combine(diskfun(fe), diskfun(fo))
    @test norm(fcombine - f) < tol
    # Check that combine cannot put together diskfuns that are not strictly
    # odd or even.
    try
        f = diskfun((x, y) -> sin(pi * x * y) + sin(pi * x))
        g = combine(f, f)
        @test false
    catch ME
        @test ME isa ChebfunError && ME.identifier == "CHEBFUN:DISKFUN:combine:parity"
    end
end
