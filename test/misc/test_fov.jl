# Port of tests/misc/test_fov.m
# Based on the test from Chebfun v4 written by Rodrigo Platte, Feb. 2009.
# (MATLAB [F, lineSegs, theta] = fov(A) is fov(A; nargout = 3); max(real(F))
# is maximum(real(F)); MATLAB norm(M, inf) of a matrix is opnorm(M, Inf).
# As in MATLAB, checks 4 and 5 use the tol of check 3.)
using Chebfun, Test, LinearAlgebra

@testset "misc/fov" begin
    pref = chebfunpref()

    # needs core: splitting constructor (fov sets pref.splitting = true); arith: real, maximum
    @test_broken begin
        A = [1 2; 3 2im]
        F = fov(A)
        err = abs(maximum(real(F)) - 3.049509756796393)
        tol = 1e2 * vscale(F) * eps()
        err < tol
    end

    # needs core: splitting constructor (fov sets pref.splitting = true); arith: abs
    @test_broken begin
        B = 7
        F = fov(B)
        err = norm(abs(F - 7))
        tol = 10 * vscale(F) * eps()
        err < tol
    end

    # needs core: splitting constructor (fov sets pref.splitting = true)
    @test_broken begin
        C = diagm([-1, 1, 1im])
        F = fov(C)
        err = abs(mean(F) - 0.25im)
        tol = 10 * vscale(F) * eps()
        err < tol
    end

    # needs core: splitting constructor (fov sets pref.splitting = true)
    @test_broken begin
        C = diagm([-1, 1, 1im])
        tol = 10 * vscale(fov(C)) * eps()
        A = [0 1 0; 0 0 0; 0 0 1]
        F, lineSegs, theta = fov(A; nargout = 3)
        err = norm(theta - pi / 3 * [1, 5], Inf)
        err < tol
    end

    # needs core: splitting constructor (fov sets pref.splitting = true)
    @test_broken begin
        C = diagm([-1, 1, 1im])
        tol = 10 * vscale(fov(C)) * eps()
        A = [0 1 0; 0 0 0; 0 0 1]
        F, lineSegs, theta = fov(A; nargout = 3)
        tmp = feval(lineSegs, [-1, 1])
        err = opnorm(real(tmp) - [1 0.25; 0.25 1], Inf)
        err < tol
    end
end
