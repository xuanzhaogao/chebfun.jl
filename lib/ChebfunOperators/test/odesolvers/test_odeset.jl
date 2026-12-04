# odeset / odeget / bvpset / bvpget (MATLAB semantics checked against R2025a)
using ChebfunCore, Chebfun1D, ChebfunOperators, Test
using ChebfunOperators: odeset, odeget, bvpset, bvpget
using ChebfunCore: MStruct, isfield

@testset "odesolvers/odeset" begin
    o = odeset()
    for f in ("AbsTol", "BDF", "Events", "InitialStep", "Jacobian", "JConstant", "JPattern",
              "Mass", "MassSingular", "MaxOrder", "MaxStep", "MinStep", "NonNegative",
              "NormControl", "OutputFcn", "OutputSel", "Refine", "RelTol", "Stats",
              "Vectorized", "MStateDependence", "MvPattern", "InitialSlope")
        @test isfield(o, f)
        @test getproperty(o, Symbol(f)) === nothing
    end
    # case-insensitive names and unique abbreviations
    o3 = odeset("reltol", 1e-5, "abst", 1e-9)
    @test o3.RelTol == 1e-5 && o3.AbsTol == 1e-9
    # errors (MATLAB:odeset:InvalidPropName / AmbiguousPropName)
    err = try odeset("Bla", 1); nothing catch e; e end
    @test err isa ChebfunError && err.identifier == "MATLAB:odeset:InvalidPropName"
    err = try odeset("M", 1); nothing catch e; e end
    @test err isa ChebfunError && err.identifier == "MATLAB:odeset:AmbiguousPropName"
    # merging: odeset(old, new) and odeset(old, name, value)
    o4 = odeset(odeset("RelTol", 1e-2), odeset("AbsTol", 1e-3))
    @test o4.RelTol == 1e-2 && o4.AbsTol == 1e-3
    o5 = odeset(o4, "RelTol", 1e-4)
    @test o5.RelTol == 1e-4 && o5.AbsTol == 1e-3 && o4.RelTol == 1e-2
    # non-odeset fields of the old structure are dropped (as in MATLAB)
    o6 = odeset(MStruct(RelTol = 1e-4, Foo = 1), "AbsTol", 1e-8)
    @test !isfield(o6, "Foo") && o6.RelTol == 1e-4
    # odeget
    @test odeget(o5, "RelTol", 1e-3) == 1e-4
    @test odeget(o5, "MaxStep", 0.5) == 0.5
    @test odeget(nothing, "RelTol", 1e-3) == 1e-3
    @test odeget(o5, "abstol") == 1e-3
    # bvpset / bvpget
    b = bvpset("RelTol", 1e-5)
    @test b.RelTol == 1e-5 && b.AbsTol === nothing
    @test isfield(b, "Nmax") && isfield(b, "FJacobian") && isfield(b, "BCJacobian")
    @test bvpget(b, "AbsTol", 1e-6) == 1e-6
    err = try bvpset("Mass", 1); nothing catch e; e end
    @test err isa ChebfunError
end
