# Port of tests/chebpref/test_chebfunpref.m
using ChebfunCore, Chebfun1D, Test
using ChebfunCore: techPref, chebfunpref_mergeTechPrefs, chebfunpref_getFactoryDefaults, chebfunpref_setDefaults, warning_off, warning_on, isfield

@testset "chebpref/chebfunpref" begin
    # Disable some warnings issued by chebtech/trigtech involving invalid
    # preference names:  these are expected in this context, since we're going
    # to have some bogus preference names floating about to test things.
    warning_off("CHEBFUN:CHEBTECH:techPref:unknownPref")
    warning_off("CHEBFUN:TRIGTECH:techPref:unknownPref")

    # Test construction from a chebfunpref.
    p = chebfunpref()
    @test isequal(p, chebfunpref(p))

    # Test construction from a struct.
    q = MStruct()
    q.splitting = true
    q.testPref = "test"
    p = chebfunpref(q)
    @test p.splitting && p.techPrefs.testPref == "test"

    # Test construction from a struct in which incomplete techPrefs
    # substructures will need to be merged.
    q = MStruct()
    q.testPref1 = "test1"
    q.techPrefs = MStruct(testPref2 = "test2")
    p = chebfunpref(q)
    @test p.techPrefs.testPref1 == "test1" && p.techPrefs.testPref2 == "test2"

    # Test overloaded subsref.
    q = MStruct()
    q.techPrefs = MStruct(testPref = "test", subPrefs = MStruct(testSubPref = "subTest"))
    p = chebfunpref(q)
    @test p.techPrefs.testPref == "test" && p.testPref == "test"
    @test p.techPrefs.subPrefs.testSubPref == "subTest" && p.subPrefs.testSubPref == "subTest"

    # Test overloaded subsasgn.
    p = chebfunpref()
    p.maxLength = 1337
    @test p.maxLength == 1337

    p.techPrefs.testPref1 = "test1"
    @test p.techPrefs.testPref1 == "test1"

    p.testPref2 = "test2"
    @test p.techPrefs.testPref2 == "test2"

    # Test construction with a non-default base set of preferences and a
    # chebfunpref with differences that need to be merged into that set.
    p = chebfunpref()
    p.domain = [-2, 7]
    p.chebfuneps = 1.0e-6
    p.maxLength = 1337
    p.bogusPref = true

    q = chebfunpref()
    q.splitting = true
    q.chebfuneps = 1.0e-12

    r = chebfunpref(p, q)
    @test isequal(r.domain, q.domain) && isequal(r.splitting, q.splitting) &&
          isequal(r.chebfuneps, q.chebfuneps) && isequal(r.maxLength, q.maxLength) &&
          isequal(r.bogusPref, p.bogusPref)

    # Test construction with a non-default base set of preferences and a
    # struct with differences that need to be merged into that set.
    q = MStruct()
    q.splitting = true
    q.chebfuneps = 1.0e-12

    r = chebfunpref(p, q)
    @test isequal(r.domain, p.domain) && isequal(r.splitting, q.splitting) &&
          isequal(r.chebfuneps, q.chebfuneps) && isequal(r.maxLength, p.maxLength) &&
          isequal(r.bogusPref, p.bogusPref)

    # Test behavior of mergeTechPrefs().
    p = MStruct()
    p.testPref = "test"
    q = MStruct()
    @test isequal(chebfunpref_mergeTechPrefs(p, q), p)

    q.testPref = "testq"
    @test chebfunpref_mergeTechPrefs(p, q).testPref == "testq"

    # Test behavior of mergeTechPrefs() for chebfunpref inputs.
    p = chebfunpref()
    p.techPrefs.testPref = "test"
    q = MStruct()
    q.testPref = "testq"
    @test isequal(chebfunpref_mergeTechPrefs(p, q), chebfunpref_mergeTechPrefs(p.techPrefs, q))
    @test isequal(chebfunpref_mergeTechPrefs(q, p), chebfunpref_mergeTechPrefs(q, p.techPrefs))

    q = chebfunpref()
    q.techPrefs.testPref = "testq"
    @test isequal(chebfunpref_mergeTechPrefs(p, q),
                  chebfunpref_mergeTechPrefs(p.techPrefs, q.techPrefs))

    # Test that chebfunpref().techPrefs returns a complete set of tech prefs.
    p = chebfunpref()

    p.tech = ChebTech2
    @test isequal(p.techPrefs, techPref(ChebTech2))

    p.tech = TrigTech
    @test isequal(p.techPrefs, techPref(TrigTech))

    # Test functions for managing default preferences.
    savedPrefs = chebfunpref()

    try
        chebfunpref_setDefaults("factory")
        factoryPrefs = chebfunpref_getFactoryDefaults()
        p = chebfunpref()
        @test isequal(p, factoryPrefs)

        chebfunpref_setDefaults("factory")
        p = chebfunpref()
        p.domain = [-2, 7]
        p.testPref = "testq"
        chebfunpref_setDefaults(p)
        @test chebfunpref().testPref == "testq" && isequal(chebfunpref().domain, [-2, 7])

        chebfunpref_setDefaults("factory")
        p = MStruct()
        p.domain = [-2, 7]
        p.testPref = "testq"
        chebfunpref_setDefaults(p)
        @test chebfunpref().testPref == "testq" && isequal(chebfunpref().domain, [-2, 7])

        chebfunpref_setDefaults("factory")
        chebfunpref_setDefaults("domain", [-2, 7], "testPref", "testq")
        @test chebfunpref().testPref == "testq" && isequal(chebfunpref().domain, [-2, 7])

        # Test getting defaults:
        @test chebfunpref().chebfuneps isa Number
        @test chebfunpref().blowupPrefs.defaultSingType isa AbstractString
        @test chebfunpref().refinementFunction isa AbstractString

        # Test setting factory defaults for individual preferences.
        chebfunpref_setDefaults("factory")
        chebfunpref_setDefaults("domain", [-2, 7])
        res1 = chebfunpref().domain
        chebfunpref_setDefaults("domain", "factory")
        res2 = chebfunpref().domain
        @test isequal(res1, [-2, 7]) && isequal(res2, factoryPrefs.domain)

        chebfunpref_setDefaults("factory")
        chebfunpref_setDefaults(["cheb2Prefs", "maxRank"], 5)
        res1 = chebfunpref().cheb2Prefs.maxRank
        chebfunpref_setDefaults(["cheb2Prefs", "maxRank"], "factory")
        res2 = chebfunpref().cheb2Prefs.maxRank
        @test isequal(res1, 5) && isequal(res2, factoryPrefs.cheb2Prefs.maxRank)

        chebfunpref_setDefaults("factory")
        chebfunpref_setDefaults("chebfuneps", 1e-6)
        res1 = chebfunpref().chebfuneps
        chebfunpref_setDefaults("chebfuneps", "factory")
        res2 = chebfunpref().chebfuneps
        @test isequal(res1, 1e-6) && isequal(res2, factoryPrefs.chebfuneps)

        chebfunpref_setDefaults("factory")
        chebfunpref_setDefaults("bogusPref", "abc")
        res1 = chebfunpref().bogusPref
        chebfunpref_setDefaults("bogusPref", "factory")
        @test isequal(res1, "abc") && !isfield(chebfunpref().techPrefs, :bogusPref)
    finally
        # Reset the preferences:
        chebfunpref_setDefaults(savedPrefs)
    end

    # Re-enable the warnings we disabled above.
    warning_on("CHEBFUN:CHEBTECH:techPref:unknownPref")
    warning_on("CHEBFUN:TRIGTECH:techPref:unknownPref")
end
