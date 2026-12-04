# Port of tests/chebop/test_jumps_manual.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/jumps_manual" begin
    pref = cheboppref()

    # BVP with nonhomogeneous jump condition
    # Toby Driscoll, June 2014
    # Based on issue #665

    tol = 1e1 * pref.bvpTol

    ##
    N = chebop((s, V) -> diff(V, 2), [-1, 1])
    N.lbc = V -> V + 1
    N.rbc = V -> V - 1
    N.bc = (s, V) -> [jump(V, 0) - 1; jump(diff(V), 0)]
    y = N \ 0

    ##
    err = zeros(5)
    err[1] = norm(N(y), Inf)
    jump1 = feval(y, 0, "right") - feval(y, 0, "left")
    err[2] = abs(jump1 - 1)
    jump2 = feval(diff(y), 0, "right") - feval(diff(y), 0, "left")
    err[3] = abs(jump2)
    err[4] = abs(y(-1) + 1)
    err[5] = abs(y(1) - 1)

    ##
    for k in 1:5
        @test err[k] < tol
    end
end
