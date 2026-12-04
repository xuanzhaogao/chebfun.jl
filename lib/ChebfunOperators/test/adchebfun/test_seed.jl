# Port of tests/adchebfun/test_seed.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

# (MATLAB feval(toFunction(J), x) is toFunction(J)(x): toFunction returns a
# Julia function.)

@testset "adchebfun/seed" begin
    # Setup
    dom = [-2, 4]
    x = chebfun(x -> x, dom)
    u = adchebfun(x)
    tol = 1e-15
    # Seed as identity operator
    u = seed(u, 1, 1)
    uJac = u.jacobian
    err = norm(toFunction(uJac)(x) - x)
    @test err < tol
    # Seed as identity function
    u = seed(u, 1, 0)
    uJac = u.jacobian
    err = norm(uJac - 1)
    @test err < tol
    # Shortcut seeding
    u = seed(u, 2, 3)
    uJac = u.jacobian
    err = norm(toFunction(uJac[2])(x) - x) +
          norm(toFunction(uJac[1])(x)) + norm(toFunction(uJac[3])(x))
    @test err < tol
    # Combination of operators and functions
    boolVec = [true, false, false, true]
    u = seed(u, 3, boolVec)
    uJac = u.jacobian
    err = norm(toFunction(uJac[1])(x)) + norm(uJac[2]) +
          norm(uJac[3] - 1) + norm(toFunction(uJac[4])(x))
    @test err < tol
    # Swap roles!
    u = seed(u, 3, .!boolVec)
    uJac = u.jacobian
    err = norm(uJac[1]) + norm(toFunction(uJac[2])(x)) +
          norm(toFunction(uJac[3])(x) - x) + norm(uJac[4])
    @test err < tol
end
