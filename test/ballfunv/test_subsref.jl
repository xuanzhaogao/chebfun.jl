using Chebfun, Test

@testset "ballfunv subsref" begin
    f = ballfun(1)
    v = ballfunv(f, 2f, 3f)
    @test Chebfun.subsref(v, "()", 2) === v(2)
    @test Chebfun.subsref(v, ".", "components") === get(v, "components")
    @test_throws Chebfun.ChebfunError Chebfun.subsref(v, "{}")
    @test isempty(Chebfun.subsref(ballfunv(), "()", 1))

    component = Chebfun.MStruct(type = "()", subs = [2])
    point = Chebfun.MStruct(type = "()", subs = (0, 0, 0))
    prop = Chebfun.MStruct(type = ".", subs = "components")
    cell = Chebfun.MStruct(type = "{}", subs = [2])
    @test Chebfun.subsref(v, component) === v(2)
    @test Chebfun.subsref(v, [component, point]) == 2
    @test Chebfun.subsref(v, [prop, component]) == [v(2)]
    @test Chebfun.subsref(v, [prop, cell]) === v(2)
    @test_throws Chebfun.ChebfunError("MATLAB:badsubscript",
        "Index in position 1 is invalid. Array indices must be positive integers or logical values.") Chebfun.subsref(v, [prop, cell, point])
    @test_throws Chebfun.ChebfunError("MATLAB:subsDotMustFollow",
        "Only a dot field name can follow ()'s.") Chebfun.subsref(v, [prop, component, point])
    @test Chebfun.subsref(v, [point, component]) == 2
    @test isempty(Chebfun.subsref(ballfunv(), [component, point]))
end
