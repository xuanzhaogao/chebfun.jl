# Port of tests/chebop/test_ivp.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/ivp" begin
    # This tests solves a linear IVP using chebop and checks
    # that the computed solution is accurate.
    # NOTE: Taken from V4 test chebop_ivp.
    pref = cheboppref()
    tol = 1e-10

    ##
    d = [-1, 1]
    x = chebfun(x -> x, d)
    A = chebop((x, u) -> diff(u) - u, d)
    A.lbc = exp(-1) - 1
    u = mldivide(A, 1 - x, pref)
    err = norm(u - (exp(x) + x))

    @test err < tol

    @testset "coupled complex initial values" begin
        A = chebop((t, u, v) -> [diff(u) - v; diff(v) + u], [0, 1])
        u0, v0 = 1 + im, 2
        for (form, lbc) in ("numeric" => [u0, v0],
                            "vector" => ((u, v) -> [u - u0, v - v0]),
                            "tuple" => ((u, v) -> (u - u0, v - v0)),
                            "ChebMatrix" => ((u, v) -> [u - u0; v - v0]))
            @testset "$form" begin
                A.lbc = lbc
                sol = mldivide(A, 0, pref)
                @test norm(vec(feval(sol, 0.0)) - [u0, v0], Inf) < tol
                @test norm(vec(feval(sol, 1.0)) -
                           [u0 * cos(1) + v0 * sin(1), v0 * cos(1) - u0 * sin(1)], Inf) < tol
            end
        end
    end
end
