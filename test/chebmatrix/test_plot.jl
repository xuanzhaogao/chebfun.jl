# Port of tests/chebmatrix/test_plot.m
# The CHEBMATRIX plot methods (plot, loglog, semilogx, semilogy) belong to
# the plotting component (RecipesBase recipes), which is not ported yet.
using Chebfun, Test, LinearAlgebra

@testset "chebmatrix/plot" begin
    d = [-2, 2]
    I = operatorBlock_eye(d)
    D = operatorBlock_diff(d)
    x = chebfun(x -> x, d)
    M = operatorBlock_mult(x .^ 2)
    S = functionalBlock_sum(d)
    E = functionalBlock_eval(d)
    A = [I+D abs(x) M; S 0 E(2); D x.^2 I]
    @test size(A) == (3, 3)
    # needs plotting: plot(A), loglog(A), semilogx(A), semilogy(A) for CHEBMATRIX
    @test_broken isdefined(Chebfun, :loglog)
    # needs chebop: eigs(chebop) for the plot(real(V), '-', imag(V), '--') test
    @test_broken isdefined(Chebfun, :chebop)
end
