# Port of tests/chebpref/test_cheboppref.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test
using ChebfunOperators: cheboppref_getFactoryDefaults, cheboppref_setDefaults

@testset "chebpref/cheboppref" begin
    # Construct from a ChebopPref and from a struct.
    p = cheboppref()
    @test isequal(p, cheboppref(p))

    q = MStruct(damping = false, plotting = "on")
    p = cheboppref(q)
    @test !p.damping && p.plotting == "on"

    # Overloaded property assignment.
    p = cheboppref()
    p.plotting = "on"
    @test p.plotting == "on"

    savedPrefs = cheboppref()
    try
        cheboppref_setDefaults("factory")
        factoryPrefs = cheboppref_getFactoryDefaults()
        p = cheboppref()
        @test isequal(p.prefList, factoryPrefs.prefList)

        cheboppref_setDefaults("factory")
        p = cheboppref()
        p.damping = false
        p.plotting = "on"
        cheboppref_setDefaults(p)
        @test !cheboppref().damping && cheboppref().plotting == "on"

        cheboppref_setDefaults("factory")
        p = MStruct(damping = false, plotting = "on")
        cheboppref_setDefaults(p)
        @test !cheboppref().damping && cheboppref().plotting == "on"

        cheboppref_setDefaults("factory")
        cheboppref_setDefaults("damping", false, "plotting", "on")
        @test !cheboppref().damping && cheboppref().plotting == "on"

        cheboppref_setDefaults(savedPrefs)
        @test cheboppref().bvpTol isa Number

        cheboppref_setDefaults("factory")
        cheboppref_setDefaults("discretization", "values")
        pref = cheboppref()
        @test pref.discretization == "values"
        pref.discretization = "coeffs"
        @test pref.discretization == "coeffs"
    finally
        cheboppref_setDefaults(savedPrefs)
    end
end
