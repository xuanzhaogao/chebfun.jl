# Port of tests/unbndfun/test_restrict.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: MStruct, feval, restrict, mmax
using Base: get
using Chebfun1D: unbndfun

@testset "unbndfun/restrict" begin
    pref = chebfunpref()
    vsm = f -> maximum(get(f, :vscale))

    singPref = copy(pref)
    singPref.blowup = true

    # Seed for random number:
    Random.seed!(6178)

    ## Functions on [-inf inf]:

    # Set the domain:
    dom = [-Inf, Inf]
    dom1 = [-1e2, -2]
    dom2 = [-2.0, 7]
    dom3 = [7.0, 1e2]
    domRestrict = [-Inf, -2, 7, Inf]

    # Generate a few random points to use as test values:
    x1 = (dom1[2] - dom1[1]) .* rand(100) .+ dom1[1]
    x2 = (dom2[2] - dom2[1]) .* rand(100) .+ dom2[1]
    x3 = (dom3[2] - dom3[1]) .* rand(100) .+ dom3[1]

    # Exponentially-decaying function:
    op = x -> x^2 * exp(-x^2)
    f = unbndfun(op, MStruct(domain = dom))
    g = restrict(f, domRestrict)
    g1Vals = feval(g[1], x1)
    g2Vals = feval(g[2], x2)
    g3Vals = feval(g[3], x3)
    fExact1 = op.(x1)
    fExact2 = op.(x2)
    fExact3 = op.(x3)
    err1 = norm(g1Vals - fExact1, Inf)
    err2 = norm(g2Vals - fExact2, Inf)
    err3 = norm(g3Vals - fExact3, Inf)
    tol1 = 10 * eps() * vsm(g[1])
    tol2 = 10 * eps() * vsm(g[2])
    tol3 = 10 * pref.chebfuneps
    @test err1 < tol1 && err2 < tol2 && err3 < tol3

    # Blow-up function:
    op = x -> x^2 * (1 - exp(-x^2))
    f = unbndfun(op, MStruct(domain = dom, exponents = [2, 2]), singPref)
    g = restrict(f, domRestrict)

    g1Vals = feval(g[1], x1)
    g2Vals = feval(g[2], x2)
    g3Vals = feval(g[3], x3)
    fExact1 = op.(x1)
    fExact2 = op.(x2)
    fExact3 = op.(x3)
    err1 = norm(g1Vals - fExact1, Inf)
    err2 = norm(g2Vals - fExact2, Inf)
    err3 = norm(g3Vals - fExact3, Inf)
    tol1 = 1e4 * eps() * vsm(g[1])
    tol2 = 1e3 * eps() * vsm(g[2])
    tol3 = 1e4 * eps() * vsm(g[3])
    @test err1 < tol1 && err2 < tol2 && err3 < tol3

    ## Functions on [a inf]:

    # Set the domain:
    dom = [1.0, Inf]
    dom1 = [1.0, 4]
    dom2 = [4.0, 23]
    dom3 = [23.0, 1e2]
    domRestrict = [1, 4, 23, Inf]

    # Generate a few random points to use as test values:
    x1 = (dom1[2] - dom1[1]) .* rand(100) .+ dom1[1]
    x2 = (dom2[2] - dom2[1]) .* rand(100) .+ dom2[1]
    x3 = (dom3[2] - dom3[1]) .* rand(100) .+ dom3[1]

    # Exponentially-decaying function:
    op = x -> (1 - exp(-x)) / x
    f = unbndfun(op, MStruct(domain = dom))
    g = restrict(f, domRestrict)

    g1Vals = feval(g[1], x1)
    g2Vals = feval(g[2], x2)
    g3Vals = feval(g[3], x3)
    fExact1 = op.(x1)
    fExact2 = op.(x2)
    fExact3 = op.(x3)
    err1 = g1Vals - fExact1
    err2 = g2Vals - fExact2
    err3 = g3Vals - fExact3
    @test norm(err1, Inf) < 1e2 * eps() * vsm(g[1]) &&
          norm(err2, Inf) < 1e2 * eps() * vsm(g[2]) &&
          norm(err3, Inf) < 1e2 * eps() * vsm(g[3])

    # Blow-up function:
    op = x -> x * (5 + exp(-x^3))
    f = unbndfun(op, MStruct(domain = dom, exponents = [0, 1]), singPref)
    g = restrict(f, domRestrict)

    g1Vals = feval(g[1], x1)
    g2Vals = feval(g[2], x2)
    g3Vals = feval(g[3], x3)
    fExact1 = op.(x1)
    fExact2 = op.(x2)
    fExact3 = op.(x3)
    err1 = g1Vals - fExact1
    err2 = g2Vals - fExact2
    err3 = g3Vals - fExact3
    @test norm(err1, Inf) < 1e2 * eps() * vsm(g[1]) &&
          norm(err2, Inf) < 1e2 * eps() * vsm(g[2]) &&
          norm(err3, Inf) < 1e2 * eps() * vsm(g[3])

    ## Functions on [-inf b]:

    # Set the domain:
    dom = [-Inf, -3 * pi]
    dom1 = [-3e2, -199]
    dom2 = [-199.0, -66]
    dom3 = [-66, -5 * pi]
    domRestrict = [-Inf, -199, -66, -5 * pi]

    # Generate a few random points to use as test values:
    x1 = (dom1[2] - dom1[1]) .* rand(100) .+ dom1[1]
    x2 = (dom2[2] - dom2[1]) .* rand(100) .+ dom2[1]
    x3 = (dom3[2] - dom3[1]) .* rand(100) .+ dom3[1]

    # Exponentially-decaying function:
    op = x -> x * exp(x)
    f = unbndfun(op, MStruct(domain = dom))
    g = restrict(f, domRestrict)

    g1Vals = feval(g[1], x1)
    g2Vals = feval(g[2], x2)
    g3Vals = feval(g[3], x3)
    fExact1 = op.(x1)
    fExact2 = op.(x2)
    fExact3 = op.(x3)
    err1 = norm(g1Vals - fExact1, Inf)
    err2 = norm(g2Vals - fExact2, Inf)
    err3 = norm(g3Vals - fExact3, Inf)
    tol1 = max(2 * vsm(g[1]), eps())
    tol2 = max(2 * vsm(g[2]), eps())
    tol3 = max(1e1 * eps() * vsm(g[3]), eps())
    @test err1 < tol1 && err2 < tol2 && err3 < tol3

    # Blow-up function:
    op = x -> x * (5 + exp(x^3)) / (dom[2] - x)
    f = unbndfun(op, MStruct(domain = dom, exponents = [0, -1]), singPref)
    g = restrict(f, domRestrict)

    g1Vals = feval(g[1], x1)
    g2Vals = feval(g[2], x2)
    g3Vals = feval(g[3], x3)
    fExact1 = op.(x1)
    fExact2 = op.(x2)
    fExact3 = op.(x3)
    err1 = g1Vals - fExact1
    err2 = g2Vals - fExact2
    err3 = g3Vals - fExact3
    @test norm(err1, Inf) < 1e1 * eps() * vsm(g[1]) &&
          norm(err2, Inf) < 1e1 * eps() * vsm(g[2]) &&
          norm(err3, Inf) < 1e3 * eps() * vsm(g[3])

    # Array-valued function:
    op = x -> [exp(x), x * exp(x), (1 - exp(x)) / x]
    f = unbndfun(op, MStruct(domain = dom))
    g = restrict(f, domRestrict)

    opm = x -> [exp.(x) x .* exp.(x) (1 .- exp.(x)) ./ x]
    g1Vals = feval(g[1], x1)
    g2Vals = feval(g[2], x2)
    g3Vals = feval(g[3], x3)
    fExact1 = opm(x1)
    fExact2 = opm(x2)
    fExact3 = opm(x3)
    err1 = abs.(g1Vals - fExact1)
    err2 = abs.(g2Vals - fExact2)
    err3 = abs.(g3Vals - fExact3)
    bound1 = eps() .* get(g[1], :vscale)
    bound2 = eps() .* get(g[2], :vscale)
    bound3 = eps() .* get(g[3], :vscale)
    @test all(maximum(err1; dims = 1) .< max.(bound1, eps())) &&
          all(maximum(err2; dims = 1) .< max.(bound2, eps())) &&
          all(maximum(err3; dims = 1) .< max.(bound3, eps()))
end
