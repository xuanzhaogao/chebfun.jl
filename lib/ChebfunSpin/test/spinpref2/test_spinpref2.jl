# Port of tests/spinpref2/test_spinpref2.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test

@testset "spinpref2/constructor" begin
    pref = spinpref2("Clim", [0, 10], "dataplot", "abs", "dealias", "off")
    @test pref.Clim == [0, 10]
    @test lowercase(pref.dataplot) == "abs"
    @test lowercase(pref.dealias) == "off"

    pref = spinpref2("iterplot", 10, "M", 100)
    @test pref.iterplot == 10
    @test pref.M == 100

    pref = spinpref2("Nplot", 2, "plot", "movie", "scheme", "lawson4")
    @test pref.Nplot == 2
    @test lowercase(pref.plot) == "movie"
    @test lowercase(pref.scheme) == "lawson4"

    pref = spinpref2("view", [10, 20])
    @test pref.view == [10, 20]
end
