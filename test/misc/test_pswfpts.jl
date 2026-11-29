# Port of tests/misc/test_pswfpts.m
# (MATLAB's w is a row vector; here a Vector, so `w*P(x,:)` is
# `transpose(w) * feval(P, x)`.)
using Chebfun, Test, LinearAlgebra
using Chebfun: colvec

@testset "misc/pswfpts" begin
    P = pswf(0:9, 4)

    # Check nodes are roots of P9:
    x, w = pswfpts(9, 4; nargout = 2)
    # pass(1) = norm(x - sort(roots(P(:,end)))) < 1e-10;
    # -- skipped: needs ROOTS of a chebfun (not ported in this component).

    # Check integrals of P(0:9):
    @test norm(colvec(sum(P)) .- colvec(transpose(w) * feval(P, x))) < 1e-10

    # Check integral of cosine(k*x):
    k = 51
    f = x -> cos.(k .* x)
    I = 2 * sin(k) / k
    x, w = pswfpts(k, k; nargout = 2)
    err = abs(dot(w, f(x)) - I)
    @test err < 1e-10

    ## Test GGQ:

    # Check nodes are roots of P9:
    x, w = pswfpts(5, 4, [-1, 1], "ggq"; nargout = 2)

    # Check integral of P(0:9):
    @test norm(colvec(sum(P)) .- colvec(transpose(w) * feval(P, x))) < 1e-10

    # Check integral of cosine(k*x):
    k = 51
    f = x -> cos.(k .* x)
    I = 2 * sin(k) / k
    x, w = pswfpts(k, k, [-1, 1], "ggq"; nargout = 2)
    err = abs(dot(w, f(x)) - I)
    @test err < 1e-10

    # Check symmetry:
    x, w = pswfpts(10, pi, [-7, 7]; nargout = 2)
    @test (norm(w .- reverse(w)) == 0) & (norm(x .+ reverse(x)) == 0)
    x, w = pswfpts(15, sqrt(2), [-7, 7], "ggq"; nargout = 2)
    @test (norm(w .- reverse(w)) == 0) & (norm(x .+ reverse(x)) == 0)

    # Check c > N regime:
    x, w = pswfpts(21, 80, "ggq"; nargout = 2)
    P = pswf(40, 80)
    @test norm(colvec(sum(P)) .- colvec(transpose(w) * feval(P, x))) < 1e-10
end
