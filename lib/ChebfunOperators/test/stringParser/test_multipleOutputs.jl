# Port of tests/chebgui/test_multipleOutputs.m: the STRINGPARSER class does
# the correct thing when called with multiple outputs.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "stringParser/multipleOutputs" begin
    # BVPS
    str = ["u(-1) = 1",
           "u(0)=1, u(2) + x = 3",
           "u = 1,v = 0,w = 3",
           "x + diff(sin(v))",
           "sum(u,0,.5) = 0",
           "fred(sin(x-y),u) = fred(cos(x-z),u)"]
    correctAnFun = ["feval(u,-1)-1",
                    "feval(u,0)-1;feval(u,2)+x-3",
                    "u-1;v;w-3",
                    "x+diff(sin(v))",
                    "sum(u,0,.5)",
                    "fred(@(x,y)sin(x-y),u)-fred(@(x,z)cos(x-z),u)"]
    correctIndVar = [["", ""], ["x", ""], ["", ""], ["x", ""], ["", ""], ["x", ""]]
    correctVarNam = [["u"], ["u"], ["u", "v", "w"], ["v"], ["u"], ["u"]]
    correctCommaSep = [0, 1, 1, 0, 0, 0]
    for k in eachindex(str)
        anFun, indVarNames, varNames, pdeVarNames, eigVarNames, commaSeparated =
            stringParser_str2anon(str[k], "bvp"; nargout = 6)
        @test anFun == correctAnFun[k] &&
              indVarNames == correctIndVar[k] &&
              varNames == correctVarNam[k] &&
              isempty(pdeVarNames) && isempty(eigVarNames) &&
              commaSeparated == correctCommaSep[k]
    end

    # EIGS
    str = ["v''-lambda*v = 0",
           "u''+u' = lam*(u + u') + x*u"]
    correctAnFun = [["diff(v,2)", "v"],
                    ["diff(u,2)+diff(u)-x.*u", "u+diff(u)"]]
    correctIndVar = [["", ""], ["x", ""]]
    correctVarNam = [["v"], ["u"]]
    correctEigNam = [["lambda"], ["lam"]]
    correctCommaSep = [0, 0]
    for k in eachindex(str)
        anFun, indVarNames, varNames, pdeVarNames, eigVarNames, commaSeparated =
            stringParser_str2anon(str[k], "eig"; nargout = 6)
        @test anFun[1] == correctAnFun[k][1] &&
              anFun[2] == correctAnFun[k][2] &&
              indVarNames == correctIndVar[k] &&
              varNames == correctVarNam[k] &&
              isempty(pdeVarNames) &&
              eigVarNames == correctEigNam[k] &&
              commaSeparated == correctCommaSep[k]
    end

    # PDES
    str = ["u_t+x*u'' = u'"]
    correctAnFun = ["-x.*diff(u,2)+diff(u)"]
    correctIndVar = [["x", "t"]]
    correctVarNam = [["u"]]
    correctPdeNam = [["u_t"]]
    correctCommaSep = [0]
    for k in eachindex(str)
        anFun, indVarNames, varNames, pdeVarNames, eigVarNames, commaSeparated =
            stringParser_str2anon(str[k], "pde"; nargout = 6)
        @test anFun == correctAnFun[k] &&
              indVarNames == correctIndVar[k] &&
              varNames == correctVarNam[k] &&
              pdeVarNames == correctPdeNam[k] &&
              isempty(eigVarNames) &&
              commaSeparated == correctCommaSep[k]
    end
end
