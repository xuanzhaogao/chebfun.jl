# Port of tests/trigtech/test_circconv.m
using ChebfunCore, Test, Random
using ChebfunCore: make, techPref, vscale

@testset "trigtech/circconv" begin
    pref = techPref(TrigTech)

    # Generate a random point to use as test values.
    Random.seed!(6178)
    x = 2 * rand() - 1

    # Check operation in the face of empty arguments.
    f = make(TrigTech)
    g = make(TrigTech, x -> sin(pi * x), nothing, pref)
    @test isempty(circconv(f, g)) && isempty(circconv(g, f))

    # Simple checks
    f_op = x -> tanh(5 * cos(pi * x))
    g_op = x -> 1.0
    f = make(TrigTech, f_op, nothing, pref)
    g = make(TrigTech, g_op, nothing, pref)

    hfg = circconv(f, g)
    hgf = circconv(g, f)
    # Answer should be zero since the functions are odd.
    approx_fg = feval(hfg, x)
    approx_gf = feval(hgf, x)
    expected = 0
    err = abs(approx_fg - expected)
    tol = 1e2 * eps()
    @test err < tol

    f_op = x -> tanh(cos(pi * x))
    a = x
    fa_op = x -> tanh(cos(pi * (x - a)))

    # Harder tests
    f = make(TrigTech, f_op, nothing, pref)
    g = circconv(f, f)

    # Computed answer at zero:
    approx = feval(g, 0)
    # Expected answer:
    expected = sum(f .* f)[1]
    err = abs(approx - expected)
    tol = 1e2 * eps() * vscale(g)[1]
    @test err < tol

    # Computed answer at x:
    approx = feval(g, x)
    # Expected answer:
    h = make(TrigTech, fa_op, nothing, pref)
    expected = sum(f .* h)[1]
    err = abs(approx - expected)
    tol = 1e2 * eps() * vscale(g)[1]
    @test err < tol
end
