# Port of tests/misc/test_ultra2ultra.m
using Chebfun, Test, LinearAlgebra

# To test, we construct a chebfun and obtain its ultraspherical coefficients
# for two values of lambda.  We then convert between these expansions using
# ultra2ultra and check the difference is within tolerance.
#
# MATLAB computes the coefficients with ultracoeffs(f, lam), which for a
# single-piece chebfun is jaccoeffs(f, length(f), lam-.5, lam-.5) scaled, i.e.
# cheb2jac(chebcoeffs, lam-.5, lam-.5) times the Gegenbauer scaling.  The
# chebfun methods jaccoeffs/legcoeffs are not yet ported, so the same
# computation is done here explicitly from the Chebyshev coefficients.
function t_ultra2ultra_ultracoeffs(f, lam)
    coeffs = f.funs[1].onefun.coeffs
    ab = lam - 0.5
    c = cheb2jac(coeffs, ab, ab)
    n = size(c, 1) - 1
    nn = collect(0:n)
    scl = (Chebfun.gamma(2 * lam) / Chebfun.gamma(lam + 0.5)) .*
          exp.(Chebfun.loggamma.(lam + 0.5 .+ nn) .- Chebfun.loggamma.(2 * lam .+ nn))
    return vec(scl .* c)
end

@testset "misc/ultra2ultra" begin
    tol = 100 * eps()

    ## Real-valued function

    f = chebfun(exp)
    lam1 = 0.6
    lam2 = 0.7
    c1 = t_ultra2ultra_ultracoeffs(f, lam1)
    c2 = t_ultra2ultra_ultracoeffs(f, lam2)
    @test norm(ultra2ultra(c1, lam1, lam2) - c2) < tol
    @test norm(ultra2ultra(c2, lam2, lam1) - c1) < tol

    ## Complex-valued function

    f = chebfun(x -> exp(im * x), [0, 3])
    lam1 = 0.6
    lam2 = 0.7
    c1 = t_ultra2ultra_ultracoeffs(f, lam1)
    c2 = t_ultra2ultra_ultracoeffs(f, lam2)
    @test norm(ultra2ultra(c1, lam1, lam2) - c2) < tol
    @test norm(ultra2ultra(c2, lam2, lam1) - c1) < tol
end
