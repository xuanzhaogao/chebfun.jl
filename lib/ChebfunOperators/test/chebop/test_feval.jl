# Port of tests/chebop/test_feval.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/feval" begin
    pref = chebfunpref()

    # MATLAB: err(length(err) + 1) = ...; pass = err < tol (one check per entry).
    err = Float64[]

    ## Scalar equation:
    dom = [0, pi]
    x = chebfun(x -> x, dom, pref)
    u = sin(x)
    Nu = diff(u, 2) + cos(u)
    N = chebop(u -> diff(u, 2) + cos(u), dom)
    push!(err, norm(feval(N, u) - Nu))
    push!(err, norm(N(u) - Nu))

    N = chebop((x, u) -> diff(u, 2) + cos(u), dom)
    push!(err, norm(feval(N, u) - Nu))
    push!(err, norm(N(u) - Nu))
    push!(err, norm(N * u - Nu))
    push!(err, norm(feval(N, x, u) - Nu))
    push!(err, norm(N(x, u) - Nu))

    ## Scalar equation, chebmatrix input:
    N = chebop(u -> diff(u, 2) + cos(u), dom)
    u = chebmatrix(Any[u])

    push!(err, norm(feval(N, u) - Nu))
    push!(err, norm(N(u) - Nu))

    N = chebop((x, u) -> diff(u, 2) + cos(u), dom)
    push!(err, norm(feval(N, u) - Nu))
    push!(err, norm(N(u) - Nu))
    push!(err, norm(N * u - Nu))
    push!(err, norm(feval(N, x, u) - Nu))
    push!(err, norm(N(x, u) - Nu))
    ## System of equations:

    N = chebop((x, u, v) -> [diff(u, 2) + cos(v); diff(v, 2) - sin(u)], dom)
    x = chebfun(x -> x, dom, pref)
    u = sin(x)
    v = exp(x)
    uv = [u; v]
    Nuv = [diff(u, 2) + cos(v); diff(v, 2) - sin(u)]
    push!(err, norm(feval(N, u, v) - Nuv))
    push!(err, norm(feval(N, x, u, v) - Nuv))
    push!(err, norm(feval(N, uv) - Nuv))
    push!(err, norm(N(u, v) - Nuv))
    push!(err, norm(N(x, u, v) - Nuv))
    push!(err, norm(N(uv) - Nuv))
    push!(err, norm(N * uv - Nuv))

    ## Quasimatrix notation, part I:
    N = chebop((x, u) -> [diff(u[1], 2) + cos(u[2]); diff(u[2], 2) - sin(u[1])])
    x = chebfun(x -> x, [0, pi], pref)
    u = [sin(x); exp(x)]
    Nu = [diff(u[1], 2) + cos(u[2]); diff(u[2], 2) - sin(u[1])]
    push!(err, norm(feval(N, u) - Nu))
    push!(err, norm(feval(N, x, u) - Nu))
    push!(err, norm(N(u) - Nu))
    push!(err, norm(N(x, u) - Nu))
    push!(err, norm(N * u - Nu))

    ## Quasimatrix notation, part II:
    N = chebop(u -> [diff(u[1], 2) + cos(u[2]); diff(u[2], 2) - sin(u[1])])
    x = chebfun(x -> x, [0, pi], pref)
    u = [sin(x); exp(x)]
    Nu = [diff(u[1], 2) + cos(u[2]); diff(u[2], 2) - sin(u[1])]
    push!(err, norm(feval(N, u) - Nu))
    push!(err, norm(N(u) - Nu))
    push!(err, norm(N * u - Nu))

    ## Test multiple RHS on an e-val problem: (From #1022)
    dom = [0, pi]
    op = (x, u, v) -> [-diff(v); diff(u)]
    bc = (x, u, v) -> [u(0); u(pi)]
    A = chebop(op, dom, bc)
    ev, ew = eigs(A; nargout = 2)
    push!(err, norm(A * ev - ev * ew) / 1e3)

    ## Happy?

    tol = 1e-12
    for k in eachindex(err)
        @test err[k] < tol
    end
end
