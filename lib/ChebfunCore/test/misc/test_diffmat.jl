# Port of tests/misc/test_diffmat.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: chebcolloc1_diffmat, chebcolloc2_diffmat, mnorm

@testset "misc/diffmat" begin
    tol = 1e-10

    N = 5
    Da = diffmat(N)
    Db = chebcolloc2_diffmat(N)
    @test mnorm(Da - Db) < tol

    N = 5
    Da = diffmat(N, [-2, 2])
    Db = chebcolloc2_diffmat(N) / 2
    @test mnorm(Da - Db) < tol

    N = 5
    Da = diffmat(N, 2, [-2, 2])
    Db = chebcolloc2_diffmat(N, 2) / 4
    @test mnorm(Da - Db) < tol

    N = 5
    Da = diffmat(N, "chebkind1")
    Db = chebcolloc1_diffmat(N, 1)
    @test mnorm(Da - Db) < tol

    N = 5
    Da = diffmat(N, 3, [-0.5, 0.5], "chebkind1")
    Db = chebcolloc1_diffmat(N, 3) * 8
    @test mnorm(Da - Db) < tol

    # (MATLAB sets cheboppref's default discretization to chebcolloc1 here;
    # diffmat does not depend on it, so this is the plain 2nd-kind check.)
    N = 5
    Da = diffmat(N, 3)
    Db = chebcolloc2_diffmat(N, 3)
    @test mnorm(Da - Db) < tol

    ## Legendre square case:
    N = 6
    p = 2
    x = legpts(N)
    op = x -> x .^ 3 .+ 1
    opp = x -> 6 .* x
    f = op(x)
    fp_exact = opp(x)
    D = diffmat(N, p, "leg")
    fp = D * f
    @test norm(fp_exact - fp, Inf) < tol

    ## periodic function:
    N = 6
    dom = [0, 2 * pi]
    x = trigpts(N)                       # (= trigtech.trigpts(N))
    x = (dom[2] - dom[1]) / 2 .* (x .- dom[1])
    f = sin.(x)
    fp_exact = -cos.(x)
    D = diffmat(N, 3, "periodic", dom)
    fp = D * f
    @test norm(fp - fp_exact, Inf) < tol

    ## Rectangular differentiation matrices:
    op = x -> x .^ 3 .+ 1
    opp = x -> 6 .* x

    ## 1st-kind grid -> 1st-kind grid:
    N = 5
    p = 2
    x = chebpts(N, 1)
    y = chebpts(N - p, 1)
    D = diffmat([N - p, N], p, [-1, 1], "chebkind1")
    @test norm(opp(y) - D * op(x), Inf) < tol
    dom = [-2, 7]
    x = chebpts(N, dom, 1)
    y = chebpts(N - p, dom, 1)
    D = diffmat([N - p, N], p, dom, "chebkind1")
    @test norm(opp(y) - D * op(x), Inf) < tol
    DD = diffmat([N, -p], p, dom, "chebkind1")
    @test mnorm(D - DD, Inf) < tol
    DD = diffmat(N, p, "rect", dom, "chebkind1")
    @test mnorm(D - DD, Inf) < tol
    DD = diffmat(N, p, dom, "rect", "chebkind1")
    @test mnorm(D - DD, Inf) < tol
    M = N - p - 1
    x = chebpts(N, dom, 1)
    y = chebpts(M, dom, 1)
    D = diffmat([M, N], p, dom, "chebkind1")
    @test norm(opp(y) - D * op(x), Inf) < tol

    ## 2nd-kind grid -> 1st-kind grid:
    N = 5
    p = 2
    x = chebpts(N)
    y = chebpts(N - p, 1)
    D = diffmat([N - p, N], p, "chebkind2", "chebkind1")
    @test norm(opp(y) - D * op(x), Inf) < tol
    dom = [-2, 7]
    x = chebpts(N, dom)
    y = chebpts(N - p, dom, 1)
    D = diffmat([N - p, N], p, dom, "chebkind2", "chebkind1")
    @test norm(opp(y) - D * op(x), Inf) < tol
    DD = diffmat([N, -p], p, dom, "chebkind2", "chebkind1")
    @test mnorm(D - DD, Inf) < tol
    DD = diffmat(N, p, "rect", dom, "chebkind2", "chebkind1")
    @test mnorm(D - DD, Inf) < tol
    DD = diffmat(N, p, dom, "rect", "chebkind2", "chebkind1")
    @test mnorm(D - DD, Inf) < tol
    M = N - p - 1
    x = chebpts(N, dom)
    y = chebpts(M, dom, 1)
    D = diffmat([M, N], p, dom, "chebkind2", "chebkind1")
    @test norm(opp(y) - D * op(x), Inf) < tol

    ## Legendre grid -> Legendre grid:
    N = 6
    p = 2
    x = legpts(N)
    y = legpts(N - p)
    D = diffmat([N - p, N], p, "leg", "leg")
    @test norm(opp(y) - D * op(x), Inf) < tol
    dom = [-2, 7]
    x = legpts(N, dom)
    y = legpts(N - p, dom)
    D = diffmat([N - p, N], p, dom, "leg", "leg")
    @test norm(opp(y) - D * op(x), Inf) < tol
    DD = diffmat([N, -p], p, dom, "leg")
    @test mnorm(D - DD, Inf) < tol
    DD = diffmat(N, p, "rect", dom, "leg")
    @test mnorm(D - DD, Inf) < tol
    DD = diffmat(N, p, dom, "rect", "leg")
    @test mnorm(D - DD, Inf) < tol
    M = N - p - 1
    x = legpts(N, dom)
    y = legpts(M, dom)
    D = diffmat([M, N], p, dom, "leg")
    @test norm(opp(y) - D * op(x), Inf) < tol

    ## Legendre grid -> 1st-kind grid:
    dom = [-2, 7]
    x = legpts(N, dom)
    y = chebpts(N - p, dom, 1)
    D = diffmat([N - p, N], p, dom, "leg", "chebkind1")
    @test norm(opp(y) - D * op(x), Inf) < tol

    ## 1st-kind grid -> Legendre grid:
    x = chebpts(N, dom, 1)
    y = legpts(N - p, dom)
    D = diffmat([N - p, N], p, dom, "chebkind1", "leg")
    @test norm(opp(y) - D * op(x), Inf) < tol

    ## 2nd-kind grid -> Legendre grid:
    x = chebpts(N, dom)
    y = legpts(N - p, dom)
    D = diffmat([N - p, N], p, dom, "chebkind2", "leg")
    @test norm(opp(y) - D * op(x), Inf) < tol

    ## 1st-kind grid -> 2nd-kind grid:
    x = chebpts(N, dom, 1)
    y = chebpts(N - p, dom)
    D = diffmat([N - p, N], p, dom, "chebkind1", "chebkind2")
    @test norm(opp(y) - D * op(x), Inf) < tol

    ## 2nd-kind grid -> 2nd-kind grid:
    x = chebpts(N, dom)
    y = chebpts(N - p, dom)
    D = diffmat([N - p, N], p, dom, "chebkind2", "chebkind2")
    @test norm(opp(y) - D * op(x), Inf) < tol

    ## Legendre grid -> 2nd-kind grid:
    x = legpts(N, dom)
    y = chebpts(N - p, dom)
    D = diffmat([N - p, N], p, dom, "leg", "chebkind2")
    @test norm(opp(y) - D * op(x), Inf) < tol

    ######################## Boundary conditions: ########################
    op = x -> exp.(x)
    dom = [-2.0, 7.0]
    a, b = op(dom[1]), op(dom[2])
    # Solve D \ rhs (rhs built from rhsfun(fp)) and return the error.
    function bcerr(xpts, ypts, rhsfun, args...)
        f = op(xpts)
        fp = op(ypts)
        D = diffmat(args...)
        ff = D \ rhsfun(fp)
        return norm(ff - f, Inf)
    end
    N = 30

    ## 1st-kind grid -> 1st-kind grid:
    x = chebpts(N, dom, 1)
    for (p, rhs, bcs, t) in (
        (1, fp -> [a; fp], ("dirichlet",), tol),
        (1, fp -> [fp; b], (nothing, "dirichlet"), tol),
        (2, fp -> [a; fp; b], (["dirichlet"], ["dirichlet"]), 1e1 * tol),
        (2, fp -> [a; a; fp], (["dirichlet", "neumann"], String[]), 1e2 * tol),
        (2, fp -> [fp; b; b], (String[], ["neumann", "dirichlet"]), 5e1 * tol),
        (2, fp -> [a; fp; b], (["dirichlet"], ["neumann"]), 2e1 * tol),
        (2, fp -> [a; fp; b], (["neumann"], ["dirichlet"]), 1e2 * tol),
        (2, fp -> [a; fp; b - a], (["neumann"], ["sum"]), 5e1 * tol))
        M = N - p
        y = chebpts(M, dom, 1)
        @test bcerr(x, y, rhs, [M, N], p, dom, "chebkind1", bcs...) < t
    end

    ## 2nd-kind grid -> 1st-kind grid:
    x = chebpts(N, dom)
    p = 1
    y = chebpts(N - p, dom, 1)
    @test bcerr(x, y, fp -> [a; fp], [N, -p], p, dom, "chebkind2", "chebkind1", ["dirichlet"]) < tol
    @test bcerr(x, y, fp -> [fp; b], [N, -p], p, dom, "chebkind2", "chebkind1", String[], ["dirichlet"]) < tol
    for (p, rhs, bcs, t) in (
        (2, fp -> [a; fp; b], ("dirichlet", ["dirichlet"]), 2e1 * tol),
        (2, fp -> [a; a; fp], (["dirichlet", "neumann"], String[]), 1e2 * tol),
        (2, fp -> [fp; b; b], (nothing, ["neumann", "dirichlet"]), 1e2 * tol),
        (2, fp -> [a; fp; b], (["dirichlet"], ["neumann"]), 1e2 * tol),
        (2, fp -> [a; fp; b], (["neumann"], ["dirichlet"]), 1e3 * tol),
        (2, fp -> [fp; b - a; b], (String[], ["sum", "dirichlet"]), 1e1 * tol))
        M = N - p
        y = chebpts(M, dom, 1)
        @test bcerr(x, y, rhs, [M, N], p, dom, "chebkind2", "chebkind1", bcs...) < t
    end

    ## legendre grid -> legendre grid:
    x = legpts(N, dom)
    p = 1
    y = legpts(N - p, dom)
    @test bcerr(x, y, fp -> [a; fp], [N, -p], p, dom, "leg", "dirichlet") < tol
    @test bcerr(x, y, fp -> [fp; b], [N, -p], p, dom, "leg", nothing, "dirichlet") < tol
    for (p, rhs, bcs, t) in (
        (2, fp -> [a; fp; b], ("dirichlet", "dirichlet"), 1e1 * tol),
        (2, fp -> [a; a; fp], (["dirichlet", "neumann"], String[]), 1e2 * tol),
        (2, fp -> [fp; b; b], (nothing, ["neumann", "dirichlet"]), 1e2 * tol),
        (2, fp -> [a; fp; b], ("dirichlet", "neumann"), 1e2 * tol),
        (2, fp -> [a; fp; b], (["neumann"], ["dirichlet"]), 1e2 * tol),
        (2, fp -> [fp; b - a; b], (nothing, ["sum", "dirichlet"]), 1e1 * tol))
        M = N - p
        y = legpts(M, dom)
        @test bcerr(x, y, rhs, [M, N], p, dom, "leg", bcs...) < t
    end

    ## Test on symmetry:
    for args in ((3,), (3, "chebkind1"), (3, "leg"), (4,), (4, "chebkind1"), (4, "leg"))
        D = diffmat(args...)
        d = D + D[end:-1:1, end:-1:1]
        @test mnorm(d, Inf) == 0
    end
end
