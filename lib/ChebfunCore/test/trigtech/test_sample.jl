# Port of tests/trigtech/test_sample.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: sample, mround

@testset "trigtech/sample" begin
    f = trigtech(x -> exp(sin(pi * x - 0.1)))

    # Test on a grid equal to length(f).
    v, p = sample(f; nargout = 2)
    p_ex = trigpts(TrigTech, length(f))
    v_ex = feval(f, p_ex)
    @test (norm(p - p_ex) < 100 * eps()) && (norm(vec(v) - v_ex) < 100 * eps())

    # Test on a grid shorter than length(f).
    m = mround(Int, length(f) / 2)
    v, p = sample(f, m; nargout = 2)
    p_ex = trigpts(TrigTech, m)
    v_ex = feval(f, p_ex)
    @test (norm(p - p_ex) < 100 * eps()) && (norm(vec(v) - v_ex) < 100 * eps())

    # Test on a grid longer than length(f).
    m = mround(Int, 2 * length(f))
    v, p = sample(f, m; nargout = 2)
    p_ex = trigpts(TrigTech, m)
    v_ex = feval(f, p_ex)
    @test (norm(p - p_ex) < 100 * eps()) && (norm(vec(v) - v_ex) < 100 * eps())
end
