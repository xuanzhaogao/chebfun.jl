# Port of tests/linop/test_integralops.m
# Test integral operators.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/integralops" begin
    tol = 1e-10
    method = (chebcolloc2, chebcolloc1)
    kind = [2, 1]
    err = zeros(2, 3)

    #%
    # Fredholm
    for k in eachindex(kind)
        d = [0, 1]
        x = chebfun(x -> x, d, "chebkind", kind[k])
        prefs = cheboppref()
        prefs.discretization = method[k]
        F = operatorBlock_fred((x, y) -> sin(2 * pi * (x - y)), d)
        A = linop(operatorBlock_eye(d) + F)
        u = chebmatrix(x .* exp(x))
        f = A * u
        v = linsolve(A, f, prefs)
        err[k, 1] = norm(u[1] - v[1])
    end

    #%
    # Volterra
    for k in eachindex(kind)
        d = [0, pi]
        x = chebfun(x -> x, d, "chebkind", kind[k])
        prefs = cheboppref()
        prefs.discretization = method[k]
        V = operatorBlock_volt((x, y) -> x .* y, d)
        f = chebmatrix(x .^ 2 .* cos(x) + (1 .- x) .* sin(x))
        A = linop(operatorBlock_eye(d) - V)
        u = linsolve(A, f, prefs)
        Au = A * u
        err[k, 2] = norm(u[1] - sin(x))
        err[k, 3] = norm(Au[1] - f[1])
    end

    @test all(vec(err) .< tol)
end
