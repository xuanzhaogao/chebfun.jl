using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test

@testset "ballfunv subsref" begin
    f = ballfun(1)
    v = ballfunv(f, 2f, 3f)
    @test Chebfun1D.subsref(v, "()", 2) === v(2)
    @test Chebfun1D.subsref(v, ".", "components") === get(v, "components")
    @test_throws ChebfunCore.ChebfunError Chebfun1D.subsref(v, "{}")
    @test isempty(Chebfun1D.subsref(ballfunv(), "()", 1))

    component = ChebfunCore.MStruct(type = "()", subs = [2])
    point = ChebfunCore.MStruct(type = "()", subs = (0, 0, 0))
    prop = ChebfunCore.MStruct(type = ".", subs = "components")
    cell = ChebfunCore.MStruct(type = "{}", subs = [2])
    @test Chebfun1D.subsref(v, component) === v(2)
    @test Chebfun1D.subsref(v, [component, point]) == 2
    @test Chebfun1D.subsref(v, [prop, component]) == reshape([v(2)], 1, 1)
    @test Chebfun1D.subsref(v, [prop, cell]) === v(2)
    @test_throws ChebfunCore.ChebfunError("MATLAB:badsubscript",
        "Index in position 1 is invalid. Array indices must be positive integers or logical values.") Chebfun1D.subsref(v, [prop, cell, point])
    @test_throws ChebfunCore.ChebfunError("MATLAB:subsDotMustFollow",
        "Only a dot field name can follow ()'s.") Chebfun1D.subsref(v, [prop, component, point])
    @test Chebfun1D.subsref(v, [point, component]) == 2
    @test isempty(Chebfun1D.subsref(ballfunv(), [component, point]))
end

@testset "ballfunv numeric subsref chains" begin
    v = ballfunv(1, 2, 3)
    par(args...) = ChebfunCore.MStruct(type = "()", subs = args)
    domain = ChebfunCore.MStruct(type = ".", subs = "domain")
    z = zeros(1, 1, 2)

    @test Chebfun1D.subsref(v, [par(2), domain]) == [0.0 1.0 -pi pi 0.0 pi]
    @test Chebfun1D.subsref(v, [par(2), domain, par(1, 2)]) == 1
    @test Chebfun1D.subsref(v, [par(z, z, z), par(2, 2)]) == 2
    @test Chebfun1D.subsref(v, [par(0, 0, 0), par([2 3])]) == reshape([2.0, 3.0], 2, 1)
    @test Chebfun1D.subsref(v, [par(0, 0, 0), par([true false true])]) == reshape([1.0, 3.0], 2, 1)
    @test Chebfun1D.subsref(v, [par(z, z, z), par([false true; true false])]) ==
          reshape([2.0, 3.0], 2, 1)
    row = zeros(1, 2)
    @test Chebfun1D.subsref(v, [par(row, row, row), par([false true true false])]) == [2.0 3.0]
    mask = reshape([false, true, true], 1, 1, 3)
    @test Chebfun1D.subsref(v, [par(row, row, row), par(mask)]) ==
          reshape([2.0, 3.0], 1, 1, 2)
    @test Chebfun1D.subsref(v, [par(0, 0, 0), par(true)]) === 1.0
    @test size(Chebfun1D.subsref(v, [par(0, 0, 0), par(false)])) == (0, 0)
    @test Chebfun1D.subsref(v, [par(0, 0, 0), par()]) == [1.0, 2.0, 3.0]

    @test Chebfun1D.subsref(v, par(complex(2, 0))) === v(2)
    @test Chebfun1D.subsref(v, par(ComplexF64[2 2])) === v(2)
    @test_throws ChebfunCore.ChebfunError("CHEBFUN:BALLFUNV:subsref:index",
        "BALLFUNV only contains three components") Chebfun1D.subsref(v, par(complex(2, 1)))

    components = ChebfunCore.MStruct(type = ".", subs = "components")
    second = ChebfunCore.MStruct(type = "{}", subs = (2,))
    @test_throws ChebfunCore.ChebfunError("MATLAB:badsubscript",
        "Index in position 1 exceeds array bounds. Index must not exceed 1.") Chebfun1D.subsref(
            v, [components, second, domain, par(2, 1)])
    @test_throws ChebfunCore.ChebfunError("MATLAB:structRefFromNonStruct",
        "Dot indexing is not supported for variables of this type.") Chebfun1D.subsref(
            v, [components, second, domain, par(1, 2)])
end

@testset "ballfunv component cell subscripts" begin
    v = ballfunv(1, 2, 3)
    prop = ChebfunCore.MStruct(type = ".", subs = "components")
    cellref(type, args...) = Chebfun1D.subsref(v, [prop, ChebfunCore.MStruct(type = type, subs = args)])

    @test Chebfun1D.subsref(v, prop) == reshape([v(1), v(2), v(3)], 1, 3)
    @test cellref("()") == reshape([v(1), v(2), v(3)], 1, 3)
    @test cellref("{}", 1, 2.0) === v(2)
    @test_throws ChebfunCore.ChebfunError("MATLAB:badsubscript",
        "Index exceeds the number of array elements.") cellref("{}", 2, 1)
    @test cellref("{}", [2 3]) === v(2)
    @test cellref("{}", 1, [3, 2]) === v(3)
    @test cellref("{}", [false true true]) === v(2)
    @test cellref("()", [2, 3]) == reshape([v(2), v(3)], 1, 2)
    @test cellref("()", reshape([2, 3], 1, 1, 2)) == reshape([v(2), v(3)], 1, 2)
    @test cellref("()", [false true; true false]) == reshape([v(2), v(3)], 1, 2)
    @test cellref("()", [2 3; 3 2]) == [v(2) v(3); v(3) v(2)]
    @test cellref("{}", 1, 2, 1) === v(2)
    @test_throws ChebfunCore.ChebfunError cellref("{}", 1, 2, 2)
    @test size(cellref("()", false)) == (0, 0)
    @test size(cellref("()", falses(0, 0))) == (0, 0)
    @test size(cellref("()", falses(0, 2))) == (1, 0)
    @test size(cellref("()", [false false false])) == (1, 0)
    @test cellref("()", 1, ":", 1) == reshape([v(1), v(2), v(3)], 1, 3)
    @test cellref("()", 1, [2, 3]) == reshape([v(2), v(3)], 1, 2)
    @test cellref("()", ":") == reshape([v(1), v(2), v(3)], 3, 1)
    cell = ChebfunCore.MStruct(type = "{}", subs = ([2 3],))
    point = ChebfunCore.MStruct(type = "()", subs = (0, 0, 0))
    @test_throws ChebfunCore.ChebfunError("MATLAB:index:expected_one_output_from_intermediate_indexing",
        "Intermediate brace '{}' indexing produced a comma-separated list with 2 values, but it must produce a single value when followed by subsequent indexing operations.") Chebfun1D.subsref(v, [prop, cell, point])
end
