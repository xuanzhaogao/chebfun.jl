# Port of tests/spinpref3/test_spinpref3.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test

@testset "spinpref3/constructor" begin
    pref = spinpref3("Clim", [0, 10], "dataplot", "abs", "dealias", "off")
    @test pref.Clim == [0, 10]
    @test lowercase(pref.dataplot) == "abs"
    @test lowercase(pref.dealias) == "off"

    pref = spinpref3("iterplot", 10, "M", 100)
    @test pref.iterplot == 10
    @test pref.M == 100

    pref = spinpref3("Nplot", 2, "plot", "movie", "scheme", "lawson4")
    @test pref.Nplot == 2
    @test lowercase(pref.plot) == "movie"
    @test lowercase(pref.scheme) == "lawson4"

    pref = spinpref3("slices", [10, 2, 4])
    @test pref.slices == [10, 2, 4]
end
