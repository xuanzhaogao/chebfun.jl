# Julia-specific: stringParser.str2anon outputs compared with MATLAB R2025a
# (strings computed with the original Chebfun; errors by identifier).
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

function _test_str2anon_matlab(s, t)
    try
        r = stringParser_str2anon(s, t)
        return r isa AbstractVector ? join(r, " ## ") : r
    catch e
        e isa ChebfunError || rethrow()
        return "ERR " * e.identifier
    end
end

@testset "stringParser/str2anon_matlab" begin
    cases = [
        ("bvp", "u'' + x*u' - 2*u = exp(x)", "@(x,u) diff(u,2)+x.*diff(u)-2.*u-exp(x)"),
        ("bvp", "0.01*u'' + 2*(1-x^2)*u + u^2 = 1", "@(x,u) 0.01.*diff(u,2)+2.*(1-x.^2).*u+u.^2-1"),
        ("bvp", "u''' - u*u'' = 0", "@(u) diff(u,3)-u.*diff(u,2)"),
        ("bvp", "-u'' + (x>0)*u = 1", "@(x,u) -diff(u,2)+(x>0).*u-1"),
        ("bvp", "u'' - (u-1)*(1+u'^2)^1.5 = 0", "@(u) diff(u,2)-(u-1).*(1+diff(u).^2).^1.5"),
        ("bvp", "u(-1) = 0, u'(1) = 2", "@(u) feval(u,-1);feval(diff(u),1)-2"),
        ("bvp", "u'(0,left) - u'(0,right)", "@(u) feval(diff(u),0,'left')-feval(diff(u),0,'right')"),
        ("bvp", "u'' + v = 1, -u + v'' = x", "@(x,u,v) [diff(u,2)+v-1;-u+diff(v,2)-x]"),
        ("bvp", "2/(3*u) - u/2/3 = 1", "@(u) 2./(3.*u)-u./2./3-1"),
        ("bvp", "u'' + 1i*u = 0", "@(u) diff(u,2)+1i.*u"),
        ("bvp", "u'' + 1e-3*u - .5 = cos(t)", "@(t,u) diff(u,2)+1e-3.*u-.5-cos(t)"),
        ("bvp", "u'' - -u = 0", "@(u) diff(u,2)+u"),
        ("bvp", "cumsum(u) + diff(u,3) + mean(u) = sum(u)", "@(u) cumsum(u)+diff(u,3)+mean(u)-sum(u)"),
        ("bvp", "sqrt(u)*abs(x) + heaviside(x-0.5)*u = 0", "@(x,u) sqrt(u).*abs(x)+heaviside((x-0.5)).*u"),
        ("bvp", "besselj(1,u) + airy(u) = r", "@(r,u) besselj(1,u)+airy(u)-r"),
        ("bvp", "u'' + sin(u)/(1+u^2) = 0", "@(u) diff(u,2)+sin(u)./(1+u.^2)"),
        ("bvp", "jump(u,0) = 1", "@(u) jump(u,0)-1"),
        ("bvp", "-(u' + u) = 0", "@(u) -diff(u)-u"),
        ("bvp", "u'' + 2.*3*u = x^2.5", "@(x,u) diff(u,2)+2.*3.*u-x.^2.5"),
        ("bvp", "u(x+1) = 0", "@(x,u) feval(u,x+1)"),
        ("bvp", "u'' + y*u = 0", "@(u,y) [diff(u,2)+y.*u]"),
        ("eig", "-u'' + x^2*u = lambda*u", "@(x,u) -diff(u,2)+x.^2.*u ## @(x,u) u"),
        ("eig", "u'' = -lam*u", "@(u) diff(u,2) ## @(u) -u"),
        ("eig", "u'''' - l*(u'' + 2*u) = 0", "@(u) diff(u,4) ## @(u) diff(u,2)+2.*u"),
        ("eig", "u'' + v = lambda*u, v'' = lambda*v", "ERR CHEBFUN:STRINGPARSER:splitTreeEIG:factors"),
        ("pde", "u_t = 0.1*u'' + u - u^3", "@(u) 0.1.*diff(u,2)+u-u.^3"),
        ("pde", "u_t = -u*u' + 0.02*u''", "@(u) -u.*diff(u)+0.02.*diff(u,2)"),
        ("pde", "-u_t + u'' = 0", "@(u) -0+diff(u,2)"),
        ("pde", "u_t = u'' + v", "@(u,v) [diff(u,2)+v]"),
        ("pde", "u_t = u'' + x*t", "ERR CHEBFUN:STRINGPARSER:lexer:tooManyIndVars"),
    ]
    for (ty, s, expected) in cases
        @test _test_str2anon_matlab(s, ty) == expected
    end
end
