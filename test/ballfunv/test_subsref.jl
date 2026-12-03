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
    @test Chebfun.subsref(v, [prop, component]) == reshape([v(2)], 1, 1)
    @test Chebfun.subsref(v, [prop, cell]) === v(2)
    @test_throws Chebfun.ChebfunError("MATLAB:badsubscript",
        "Index in position 1 is invalid. Array indices must be positive integers or logical values.") Chebfun.subsref(v, [prop, cell, point])
    @test_throws Chebfun.ChebfunError("MATLAB:subsDotMustFollow",
        "Only a dot field name can follow ()'s.") Chebfun.subsref(v, [prop, component, point])
    @test Chebfun.subsref(v, [point, component]) == 2
    @test isempty(Chebfun.subsref(ballfunv(), [component, point]))
end

@testset "ballfunv component cell subscripts" begin
    v = ballfunv(1, 2, 3)
    prop = Chebfun.MStruct(type = ".", subs = "components")
    cellref(type, args...) = Chebfun.subsref(v, [prop, Chebfun.MStruct(type = type, subs = args)])

    @test Chebfun.subsref(v, prop) == reshape([v(1), v(2), v(3)], 1, 3)
    @test cellref("{}", 1, 2.0) === v(2)
    @test_throws Chebfun.ChebfunError("MATLAB:badsubscript",
        "Index exceeds the number of array elements.") cellref("{}", 2, 1)
    @test cellref("{}", [2 3]) === v(2)
    @test cellref("{}", 1, [3, 2]) === v(3)
    @test cellref("{}", [false true true]) === v(2)
    @test cellref("()", [2, 3]) == reshape([v(2), v(3)], 1, 2)
    @test cellref("()", reshape([2, 3], 1, 1, 2)) == reshape([v(2), v(3)], 1, 2)
    @test cellref("()", [false true; true false]) == reshape([v(2), v(3)], 1, 2)
    @test cellref("()", [2 3; 3 2]) == [v(2) v(3); v(3) v(2)]
    @test cellref("{}", 1, 2, 1) === v(2)
    @test_throws Chebfun.ChebfunError cellref("{}", 1, 2, 2)
    @test size(cellref("()", false)) == (0, 0)
    @test size(cellref("()", falses(0, 0))) == (0, 0)
    @test size(cellref("()", falses(0, 2))) == (1, 0)
    @test size(cellref("()", [false false false])) == (1, 0)
    @test cellref("()", 1, ":", 1) == reshape([v(1), v(2), v(3)], 1, 3)
    @test cellref("()", 1, [2, 3]) == reshape([v(2), v(3)], 1, 2)
    @test cellref("()", ":") == reshape([v(1), v(2), v(3)], 3, 1)
    cell = Chebfun.MStruct(type = "{}", subs = ([2 3],))
    point = Chebfun.MStruct(type = "()", subs = (0, 0, 0))
    @test_throws Chebfun.ChebfunError("MATLAB:index:expected_one_output_from_intermediate_indexing",
        "Intermediate brace '{}' indexing produced a comma-separated list with 2 values, but it must produce a single value when followed by subsequent indexing operations.") Chebfun.subsref(v, [prop, cell, point])
end
