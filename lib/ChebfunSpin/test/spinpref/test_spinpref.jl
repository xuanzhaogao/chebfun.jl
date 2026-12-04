# Port of tests/spinpref/test_spinpref.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, ChebfunSpin, Test

@testset "spinpref/constructor" begin
    pref = spinpref("Ylim", [0, 1], "dataplot", "real", "dealias", "on")
    @test pref.Ylim == [0, 1]
    @test lowercase(pref.dataplot) == "real"
    @test lowercase(pref.dealias) == "on"

    pref = spinpref("iterplot", 10, "M", 100)
    @test pref.iterplot == 10
    @test pref.M == 100

    pref = spinpref("Nplot", 2, "plot", "movie", "scheme", "lawson4")
    @test pref.Nplot == 2
    @test lowercase(pref.plot) == "movie"
    @test lowercase(pref.scheme) == "lawson4"
end
