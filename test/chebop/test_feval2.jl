# Port of tests/chebop/test_feval2.m
using Chebfun, Test, LinearAlgebra

@testset "chebop/feval2" begin
    pref = chebfunpref()

    # A function to test whether an expression crashes or not.
    # Taken from tests/chebfun/test_plot.m (MATLAB subfunction doesNotCrash).
    doesNotCrash = fn -> try
        fn()
        true
    catch
        false
    end

    ## Check chebop application
    op = (x, u) -> diff(u, 2) + x .* u
    bc = (x, u) -> [u(-1); u(1)]
    A = chebop(op, [-1, 1], bc)
    ev, ew = eigs(A; nargout = 2)
    @test doesNotCrash(() -> A * chebfun(ev))
    @test doesNotCrash(() -> A * quasimatrix(ev))
    # needs linop: times(::ChebFun, ::ChebMatrix) (MATLAB chebmatrix/times,
    # for x .* u with an array-valued x and a CHEBMATRIX u)
    @test_broken doesNotCrash(() -> A * ev)
end
