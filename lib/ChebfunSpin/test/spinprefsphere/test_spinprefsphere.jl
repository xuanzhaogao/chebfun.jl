# Port of tests/spinprefsphere/test_spinprefsphere.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test

@testset "spinprefsphere/constructor" begin
    pref = spinprefsphere("Clim", [0, 10], "dataplot", "abs", "dealias", "off")
    @test pref.Clim == [0, 10]
    @test lowercase(pref.dataplot) == "abs"
    @test lowercase(pref.dealias) == "off"

    pref = spinprefsphere("iterplot", 10)
    @test pref.iterplot == 10

    pref = spinprefsphere("Nplot", 2, "plot", "movie")
    @test pref.Nplot == 2
    @test lowercase(pref.plot) == "movie"

    pref = spinprefsphere("view", [10, 20])
    @test pref.view == [10, 20]
end
