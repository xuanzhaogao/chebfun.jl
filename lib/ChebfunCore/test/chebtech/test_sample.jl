# Port of tests/chebtech/test_sample.m
using ChebfunCore, Test, LinearAlgebra
using ChebfunCore: make, techPref, feval_mat, chebpts, sample, mround, mnorm

@testset "chebtech/sample" begin
    for testclass in (ChebTech1, ChebTech2)
        f = make(testclass, x -> sin(x - 0.1))

        # Test on a grid equal to length(f).
        v, p = sample(f; nargout = 2)
        p_ex = chebpts(testclass, length(f))
        v_ex = feval_mat(f, p_ex)
        @test (mnorm(p - p_ex) < 100 * eps()) && (mnorm(v - v_ex) < 100 * eps())

        # Test on a grid shorter than length(f).
        m = mround(Int, length(f) / 2)
        v, p = sample(f, m; nargout = 2)
        p_ex = chebpts(testclass, m)
        v_ex = feval_mat(f, p_ex)
        @test (mnorm(p - p_ex) < 100 * eps()) && (mnorm(v - v_ex) < 100 * eps())

        # Test on a grid longer than length(f).
        m = mround(Int, 2 * length(f))
        v, p = sample(f, m; nargout = 2)
        p_ex = chebpts(testclass, m)
        v_ex = feval_mat(f, p_ex)
        @test (mnorm(p - p_ex) < 100 * eps()) && (mnorm(v - v_ex) < 100 * eps())
    end
end
