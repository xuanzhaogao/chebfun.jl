# Port of tests/chebfun/test_trig.m
# (Each chebfun function is paired with the numeric function giving MATLAB's
# value; out-of-domain real inputs give complex results in MATLAB: macosh,
# macoth, macsc, masec.  MATLAB acscd/asecd are acsc/asec in degrees.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using ChebfunCore: macosh, macoth, macsc, masec

@testset "chebfun/trig" begin
    # Get preferences.
    pref = chebfunpref()
    pref.splitting = true

    # Chebfun SINC differs in definition from MATLAB's SINC, so define a special
    # function for it here (applied to the chebfun as well).
    mysinc(x, varargin...) = sin.(x) ./ x

    # Generate a few random points in [-1 1] to use as test values.
    Random.seed!(7681)
    xr = 2 .* rand(1000) .- 1

    # List of trigonometric functions to test: (chebfun function called as
    # op(f, pref), exact numeric function).
    trigFunctions = ((acos, acos), (acosd, acosd), (acosh, macosh), (acot, acot),
                     (acotd, acotd), (acoth, macoth), (acsc, macsc),
                     (acscd, x -> macsc(x) * 180 / pi), (acsch, acsch), (asec, masec),
                     (asecd, x -> masec(x) * 180 / pi), (asech, asech), (asin, asin),
                     (asind, asind), (asinh, asinh), (atan, atan), (atand, atand),
                     (atanh, atanh), (cos, cos), (cosd, cosd), (cosh, cosh), (cot, cot),
                     (cotd, cotd), (coth, coth), (csc, csc), (cscd, cscd), (csch, csch),
                     (sec, sec), (secd, secd), (sech, sech), (sin, sin), (sind, sind),
                     (sinh, sinh), (tan, tan), (tand, tand), (tanh, tanh),
                     (mysinc, mysinc))

    # [TODO]: Add tests for ATAN2() and ATAN2D().

    # Function with which we will be composing.  (The reason for the shift and
    # scaling, etc. is to prevent any problems with the functions under test
    # from evaluating to Inf.)
    base_op = x -> sign(x - 0.1) * abs(x + 0.2) * sin(3 * x) * (pi / 16) + pi / 8
    f = chebfun(base_op, [-1, -0.2, 0.1, 1], pref)

    # Do the tests.
    for (trig_op, trig_num) in trigFunctions
        g_exact = x -> trig_num(base_op(x))
        g = trig_op(f, pref)
        err = feval(g, xr) - g_exact.(xr)
        @test norm(err, Inf) < 50 * vscale(g) * eps()
    end
end
