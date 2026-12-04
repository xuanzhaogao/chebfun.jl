# Port of tests/chebop/test_zerothOrder.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/zerothOrder" begin
    # Solve problems without any differentiation/integration

    ## Do a manual Newton iteration to check everything is working at lower levels
    x = chebfun(x -> x)
    # RHS
    f = sin(x) + 2
    # Initial guess
    u = 0 * x
    op = u -> u .^ 2 + sin(u) + exp(u) - f
    p = cheboppref()
    p.discretization = chebcolloc2
    normdel = Inf
    while normdel > 1e-10
        uad = ChebfunOperators.adchebfun(u)
        res = op(uad)
        del = linsolve(linop(res.jacobian), res.func, p)
        normdel = norm(del)
        u = chebfun(u)
        u = u - del
    end

    @test normdel < 1e-10

    ## Iteration with CHEBOPs
    x = chebfun(x -> x)
    f = sin(4 * x) + 2
    N = chebop(u -> 4 * u .^ 2 - x + 0.1 + sin(u))
    u = N \ f
    @test norm(N(u) - f) < 1e-10

    ## Coupled systems
    x = chebfun(x -> x)
    f = sin(4 * x) + 2
    N = chebop((x, u, v) -> [u .^ 2 - x + 0.1 + sin(v); v + exp(v) + u])
    u, v = mldivide(N, [f; f]; nargout = 2)
    @test norm(N(u, v) - [f; f]) < 1e-10
end
