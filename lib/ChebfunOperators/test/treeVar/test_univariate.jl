# Port of tests/treeVar/test_univariate.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra, SpecialFunctions

@testset "treeVar/univariate" begin
    # Generates a number of functions that we convert to first order format,
    # evaluates them, and checks that they match the expected results.
    dom = [0, 2]
    # Used for setting up functions we convert to first order form.
    rhs = 3.2
    alp = 2
    # Arguments we eventually evaluate the functions at:
    tArg = 1
    uArg = [0.4, 0.2]
    # List of methods that we want to test, each with the MATLAB-semantics
    # function on doubles used in the manually constructed first order
    # reformulation (MATLAB applies the same METHOD to doubles; e.g.
    # acoth(0.4) is complex in MATLAB but throws in Julia).
    M = ChebfunOperators
    testMethods = [
        (abs, abs), (acos, M.macos), (acosd, M._elementary_macosd),
        (acot, M._elementary_macot), (acoth, M.macoth), (acsc, M.macsc),
        (acscd, M._elementary_macscd), (acsch, M._elementary_macsch), (airy, M.mairy),
        (asec, M.masec), (asecd, M._elementary_masecd), (asech, M.masech),
        (asin, M.masin), (asind, M._elementary_masind), (asinh, M.masinh),
        (atan, M.matan), (atand, M._elementary_matand), (atanh, M.matanh),
        (conj, conj), (cos, cos), (cosd, cosd), (cosh, M.mcosh), (cot, M._elementary_mcot),
        (cotd, cotd), (coth, M._elementary_mcoth), (csc, csc), (cscd, cscd),
        (csch, M._elementary_mcsch), (exp, M.mexp), (expm1, M.mexpm1), (imag, imag),
        (log, M.mlog), (log10, M.mlog10), (log1p, M.mlog1p), (log2, M.mlog2),
        (pow2, x -> M.mpower(2, x)), (real, real), (sec, sec), (secd, secd),
        (sech, M._elementary_msech), (sin, sin), (sind, sind), (sinh, M.msinh),
        (sqrt, M.msqrt), (tan, M.mtan), (tand, tand), (tanh, M.mtanh),
        (M.uminus, x -> -x), (M.uplus, identity)]
    errors = zeros(length(testMethods))
    for mCounter in eachindex(testMethods)
        # Current method we're testing:
        method, dmethod = testMethods[mCounter]
        # A function that calls the current method of interest:
        myFun = u -> diff(u, 2) + diff(u) + alp * method(u)
        # Convert MYFUN to first order system:
        anonFun = treeVar_toFirstOrder(myFun, rhs, dom)[1]
        # The correct first order reformulation of MYFUN:
        correctFun = (t, u) -> [u[2]; rhs - u[2] - alp * dmethod(u[1])]
        # Compare the results of the converted and the manual functions:
        errors[mCounter] = norm(anonFun(tArg, uArg) - correctFun(tArg, uArg))
    end
    for k in eachindex(errors)
        @test errors[k] < 10 * eps()
    end
end
