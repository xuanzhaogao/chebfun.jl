# Port of tests/chebgui/test_stringParser.m: the STRINGPARSER class does the
# correct thing in a few different situations.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "stringParser/stringParser" begin
    # BVPs
    str = ["u(0) = 1",
           "u(-1) = 1",
           "u(0)=1, u(2) = 3",
           "u = 1,v = 0,w = 3",
           "u(end),u(1,left)",
           "diff(sin(u))",
           "diff(sin(u),2)",
           "diff(u^2) + sin(x)*u = 1",
           "feval(u,sqrt(2))",
           "feval(u,0,left)",
           "sum(u) = 0",
           "sum(u,0,.5) = 0",
           "volt(sin(x-y),u) = 0",
           "fred(sin(x-y),u) = fred(cos(x-z),u)",
           "u + fred(sin(2*pi*(y-x)),u) = feval(u,0,left)"]
    correctBVP = ["@(u) feval(u,0)-1",
                  "@(u) feval(u,-1)-1",
                  "@(u) feval(u,0)-1;feval(u,2)-3",
                  "@(u,v,w) [u-1;v;w-3]",
                  "@(u) feval(u,'end');feval(u,1,'left')",
                  "@(u) diff(sin(u))",
                  "@(u) diff(sin(u),2)",
                  "@(x,u) diff(u.^2)+sin(x).*u-1",
                  "@(u) feval(u,sqrt(2))",
                  "@(u) feval(u,0,'left')",
                  "@(u) sum(u)",
                  "@(u) sum(u,0,.5)",
                  "@(x,u) volt(@(x,y)sin(x-y),u)",
                  "@(x,u) fred(@(x,y)sin(x-y),u)-fred(@(x,z)cos(x-z),u)",
                  "@(x,u) u+fred(@(x,y)sin(2.*pi.*(y-x)),u)-feval(u,0,'left')"]
    for k in eachindex(str)
        @test stringParser_str2anon(str[k], "bvp") == correctBVP[k]
    end

    # EIGS
    str = ["u''-lambda*u = 0",
           "u' + sin(x)*u = lambda*u",
           "u''+u' = lambda*(u + u') + u"]
    correct = [["@(u) diff(u,2)", "@(u) u"],
               ["@(x,u) diff(u)+sin(x).*u", "@(x,u) u"],
               ["@(u) diff(u,2)+diff(u)-u", "@(u) u+diff(u)"]]
    for k in eachindex(str)
        outEIG = stringParser_str2anon(str[k], "eig")
        # (MATLAB's test only records the comparison of the last entry.)
        for j in eachindex(outEIG)
            @test outEIG[j] == correct[k][j]
        end
    end

    # PDES
    str = ["u_t+x*u'' = u'"]
    correct = ["@(x,t,u) -x.*diff(u,2)+diff(u)"]
    for k in eachindex(str)
        @test stringParser_str2anon(str[k], "pde") == correct[k]
    end
end
