# Ports of the static testing methods of @adchebfun: taylorTesting.m,
# taylorTestingBinary.m, testUnary.m, valueTesting.m, valueTestingBinary.m.
#
# Functions with several outputs (MATLAB `[a, b, c] = f(u)`, e.g. ellipj)
# are called as `f(u; nargout = numOut)` and must then return a tuple.

# Evaluate F with NUMOUT outputs; always returns a tuple.
function _adchebfun_callN(f, u, numOut)
    numOut == 1 && return (f(u),)
    return Tuple(f(u; nargout = numOut))
end

# MATLAB min(A, [], 2) (NaNs ignored) as a column vector.
_adchebfun_minrows(A::AbstractMatrix) = [mminimum(vec(A[i, :])) for i in axes(A, 1)]

# MATLAB bsxfun(@rdivide, diff(log(nDiff)), diff(log(fact.^(2:hMax+1))')).
function _adchebfun_orders(nDiff, fact, hMax)
    h = log.(mpower.(fact, collect(2.0:hMax+1)))
    return diff(log.(nDiff), dims = 1) ./ diff(h)
end

"""
    order1, order2, nDiff2 = adchebfun_taylorTesting(f, hMax=4, numOut=1, plotting=0)

Port of the static method `adchebfun.taylorTesting`: test that ADCHEBFUN
constructs the correct derivatives of the function handle `f` by Taylor
testing (Birkisson's DPhil thesis): with a perturbation `h du`,
`||F(u + h du) - F(u)||` is O(h) (ORDER1 close to 1) and
`||F(u + h du) - F(u) - h F'(u) du||` is O(h^2) (ORDER2 close to 2).
`numOut` is the number of outputs of `f` (e.g. 3 for ellipj; `f` is then
called as `f(u; nargout = numOut)`).
"""
function adchebfun_taylorTesting(f, hMax = 4, numOut = 1, plotting = 0)
    # Seed random generator to ensure the same values.
    seedRNG(6179)
    # Length of test function and perturbation:
    N = 8
    # Initial u we evaluate f at:
    u = adchebfun(chebfun(0.1 .* rand(N, 1) .+ 0.5, [-1, 1]))
    # Chebfun used to create a perturbation:
    p = chebfun(0.01 .* rand(N, 1) .+ 0.05, [-1, 1])

    # Vectors for storing information about convergence:
    nDiff1 = zeros(hMax, numOut)
    nDiff2 = zeros(hMax, numOut)
    # Factor we decrease by:
    fact = 1 / 5
    # Evaluate F at u:
    fu = _adchebfun_callN(f, u, numOut)
    for hCounter in 1:hMax
        # Compute a perturbation function:
        pert = mtimes(mpower(fact, hCounter + 1), p)
        # Evaluate f at the function obtained by adding the perturbation to u:
        fuPert = _adchebfun_callN(f, plus(u, pert), numOut)
        # Expect this to be O(h)
        nDiff1[hCounter, :] = [norm(minus(a, b), Inf) for (a, b) in zip(fuPert, fu)]
        # Use derivative information as well. Expect this to be O(h^2)
        nDiff2[hCounter, :] = [norm(minus(minus(a, b), _adchebfun_mtimes(b.jacobian, pert)), Inf)
                               for (a, b) in zip(fuPert, fu)]
    end

    # Expect this to have entries close to 1
    order1 = _adchebfun_orders(nDiff1, fact, hMax)
    # Expect this to have entries close to 2
    order2 = _adchebfun_orders(nDiff2, fact, hMax)
    # We expect order1 to have values around 1 and order2 to have values
    # around 2. Thus, we can simply take the minimum values of each row.
    order1 = _adchebfun_minrows(order1)
    order2 = _adchebfun_minrows(order2)
    # (Plotting is not supported.)
    return order1, order2, nDiff2
end

"""
    order1, order2, nDiff2 = adchebfun_taylorTestingBinary(f, hMax=3, plotting=0)

Port of the static method `adchebfun.taylorTestingBinary`: Taylor testing
of the binary operator `f` for the combinations ADCHEBFUN/ADCHEBFUN,
ADCHEBFUN/CHEBFUN, CHEBFUN/ADCHEBFUN, ADCHEBFUN/SCALAR, SCALAR/ADCHEBFUN
(the columns of the outputs).
"""
function adchebfun_taylorTestingBinary(func, hMax = 3, plotting = 0)
    # Seed random generator to ensure same values.
    seedRNG(6179)
    # Length of test functions and perturbations:
    N = 8
    # Generate two arbitrary ADCHEBFUN objects to evaluate the function at:
    u1 = adchebfun(chebfun(0.1 .* rand(N, 1) .+ 0.5, [-1, 1]))
    u2 = adchebfun(chebfun(0.1 .* rand(N, 1) .+ 0.5, [-1, 1]))
    # Create copies with re-seeded derivatives (i.e., 1x2 CHEBMATRIX
    # derivatives)
    v1 = seed(u1, 1, 2)
    v2 = seed(u2, 2, 2)
    # Also create two arbitrary CHEBFUNS to test with
    w1 = chebfun(0.1 .* rand(N, 1) .+ 0.5)
    w2 = chebfun(0.1 .* rand(N, 1) .+ 0.5)
    # And two scalars to test with:
    s1 = rand()
    s2 = rand()
    # Two CHEBFUNS used to create perturbations:
    p1 = chebfun(0.01 .* rand(N, 1) .+ 0.05, [-1, 1])
    p2 = chebfun(0.01 .* rand(N, 1) .+ 0.05, [-1, 1])

    # Evaluate func at the various combinations of variables:
    v1v2 = func(v1, v2)
    u1w2 = func(u1, w2)
    w1u2 = func(w1, u2)
    u1s2 = func(u1, s2)
    s1u2 = func(s1, u2)
    # Extract Frechet derivatives:
    v1v2Jac = v1v2.jacobian
    u1w2Jac = u1w2.jacobian
    w1u2Jac = w1u2.jacobian
    u1s2Jac = u1s2.jacobian
    s1u2Jac = s1u2.jacobian

    # Vectors for storing information about convergence
    nDiff1 = zeros(hMax, 5)
    nDiff2 = zeros(hMax, 5)
    # Factor we decrease by
    fact = 1 / 5
    for hCounter in 1:hMax
        # Compute a perturbation function
        pert1 = mtimes(mpower(fact, hCounter + 1), p1)
        pert2 = mtimes(mpower(fact, hCounter + 1), p2)
        # Evaluate the function at the perturbed ADCHEBFUN objects
        v1v2Pert = func(plus(v1, pert1), plus(v2, pert2))
        u1w2Pert = func(plus(u1, pert1), w2)
        w1u2Pert = func(w1, plus(u2, pert2))
        u1s2Pert = func(plus(u1, pert1), s2)
        s1u2Pert = func(s1, plus(u2, pert2))
        # Expect this to be O(h)
        nDiff1[hCounter, 1] = norm(minus(v1v2Pert, v1v2), Inf)
        nDiff1[hCounter, 2] = norm(minus(u1w2Pert, u1w2), Inf)
        nDiff1[hCounter, 3] = norm(minus(w1u2Pert, w1u2), Inf)
        nDiff1[hCounter, 4] = norm(minus(u1s2Pert, u1s2), Inf)
        nDiff1[hCounter, 5] = norm(minus(s1u2Pert, s1u2), Inf)
        # Use derivative information as well. Expect this to be O(h^2) for
        # nonlinear operators, and machine error for linear operators.  (If
        # the output is a scalar, cast to a CHEBMATRIX so that the first
        # element can be accessed.)
        v1v2JacPert = chebmatrix(mtimes(v1v2Jac, vertcat(pert1, pert2)))
        nDiff2[hCounter, 1] = norm(minus(minus(v1v2Pert, v1v2), v1v2JacPert[1]), Inf)
        nDiff2[hCounter, 2] = norm(minus(minus(u1w2Pert, u1w2), _adchebfun_mtimes(u1w2Jac, pert1)), Inf)
        nDiff2[hCounter, 3] = norm(minus(minus(w1u2Pert, w1u2), _adchebfun_mtimes(w1u2Jac, pert2)), Inf)
        nDiff2[hCounter, 4] = norm(minus(minus(u1s2Pert, u1s2), _adchebfun_mtimes(u1s2Jac, pert1)), Inf)
        nDiff2[hCounter, 5] = norm(minus(minus(s1u2Pert, s1u2), _adchebfun_mtimes(s1u2Jac, pert2)), Inf)
    end

    # Expect this to have entries close to 1
    order1 = _adchebfun_orders(nDiff1, fact, hMax)
    # Expect this to have entries close to 2
    order2 = _adchebfun_orders(nDiff2, fact, hMax)
    return order1, order2, nDiff2
end

"""
    pass = adchebfun_testUnary(funcList, tol=1e-2)

Port of the static method `adchebfun.testUnary`: test values
(`valueTesting`), derivatives (`taylorTesting`) and linearity information
(expected nonlinear) for a list of unary functions.  Returns a 3 x n matrix
of pass flags.
"""
function adchebfun_testUnary(funcList, tol = 1e-2)
    # Initialise vector with pass information
    pass = zeros(3, length(funcList))
    # Do the tests.
    for k in eachindex(funcList)
        # Call the valueTesting method, which also returns linearity information
        err, lin = adchebfun_valueTesting(funcList[k])
        # First, check that the computed function values match what we expect
        pass[1, k] = abs(err) < 50 * eps()
        # Call the taylorTesting method
        order1, order2 = adchebfun_taylorTesting(funcList[k])
        # We expect all elements of ORDER1 to be close to 1, and of ORDER2 to
        # be close to 2.
        pass[2, k] = (mmaximum(abs.(order1 .- 1)) < tol) & (mmaximum(abs.(order2 .- 2)) < tol)
        # Check that we received the correct linearity information
        pass[3, k] = all(lin .== 0)
    end
    return pass
end

"""
    err, lin = adchebfun_valueTesting(f, numOut=1)

Port of the static method `adchebfun.valueTesting`: the infinity norm of
the difference between applying `f` to a CHEBFUN and to the corresponding
ADCHEBFUN (should be zero), and the linearity information of the result
(a vector with one entry per output).
"""
function adchebfun_valueTesting(f, numOut = 1)
    # Seed random generator to ensure same values.
    seedRNG(6179)
    # Length of test functions:
    N = 8
    # Generate an arbitrary CHEBFUN to evaluate the function at:
    u = plus(mtimes(0.1, chebfun(rand(N, 1))), 0.5)
    # Construct a corresponding ADCHEBFUN:
    v = adchebfun(u)
    # Evaluate f at both u and v.
    fu = _adchebfun_callN(f, u, numOut)
    fv = _adchebfun_callN(f, v, numOut)
    # We should expect that the FUNC field of FV matches the FU
    err = maximum([norm(_adchebfun_minus(a, b.func), Inf) for (a, b) in zip(fu, fv)])
    # Is the output linear?
    lin = [isLinear(b) for b in fv]
    return err, lin
end

"""
    err, lin = adchebfun_valueTestingBinary(f)

Port of the static method `adchebfun.valueTestingBinary`: value test and
linearity information of the binary operator `f` for the combinations
ADCHEBFUN/ADCHEBFUN, ADCHEBFUN/CHEBFUN, CHEBFUN/ADCHEBFUN, ADCHEBFUN/SCALAR,
SCALAR/ADCHEBFUN (1 x 5 vectors).
"""
function adchebfun_valueTestingBinary(func)
    # Seed random generator to ensure same values.
    seedRNG(6179)
    # Length of test functions:
    N = 8
    # Generate two arbitrary CHEBFUN objects to evaluate the function at:
    u1 = chebfun(0.1 .* rand(N, 1) .+ 0.5)
    u2 = chebfun(0.1 .* rand(N, 1) .+ 0.5)
    # Construct corresponding ADCHEBFUN objects, seeded so that the
    # dimensions of their derivatives are correct:
    v1 = seed(adchebfun(u1), 1, 2)
    v2 = seed(adchebfun(u2), 2, 2)
    # Also create two arbitrary CHEBFUNS to test with:
    w1 = chebfun(0.1 .* rand(N, 1) .+ 0.5)
    w2 = chebfun(0.1 .* rand(N, 1) .+ 0.5)
    # And finally two scalars to test with:
    s1 = rand()
    s2 = rand()
    # Initialise error and linearity vectors:
    err = zeros(1, 5)
    lin = zeros(1, 5)
    # ADCHEBFUN and ADCHEBFUN:
    v1v2 = func(v1, v2)
    # ADCHEBFUN and CHEBFUN:
    v1w2 = func(v1, w2)
    w1v2 = func(w1, v2)
    # ADCHEBFUN and SCALAR:
    v1s2 = func(v1, s2)
    s1v2 = func(s1, v2)
    # Do CHEBFUN counterparts for allowing comparing values:
    u1u2 = func(u1, u2)
    u1w2 = func(u1, w2)
    w1u2 = func(w1, u2)
    u1s2 = func(u1, s2)
    s1u2 = func(s1, u2)
    # Compare values
    err[1] = norm(_adchebfun_minus(v1v2.func, u1u2))
    err[2] = norm(_adchebfun_minus(v1w2.func, u1w2))
    err[3] = norm(_adchebfun_minus(w1v2.func, w1u2))
    err[4] = norm(_adchebfun_minus(v1s2.func, u1s2))
    err[5] = norm(_adchebfun_minus(s1v2.func, s1u2))
    # Linearity information
    lin[1] = isLinear(v1v2)
    lin[2] = isLinear(v1w2)
    lin[3] = isLinear(w1v2)
    lin[4] = isLinear(v1s2)
    lin[5] = isLinear(s1v2)
    return err, lin
end
