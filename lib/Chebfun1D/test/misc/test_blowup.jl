# Port of tests/misc/test_blowup.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: vscale, linspace, warning_off, warning_state, warning_set

# (MATLAB `blowup()` used in an expression has nargout = 1: here
# `blowup(...; nargout = 1)` returns the previous state.)

@testset "misc/blowup" begin
    pref = chebfunpref()

    # Store current global state.
    p = chebfunpref()
    chebfunpref_setDefaults("factory")

    warnState = warning_state("CHEBFUN:blowup:deprecated")
    warning_off("CHEBFUN:blowup:deprecated")
    try
        # Testing takes place inside this TRY FINALLY.

        @test blowup(; nargout = 1) == 0

        @test blowup("on"; nargout = 1) == 0

        @test blowup(; nargout = 1) == 1

        F = x -> 1 / (x + 1)
        f = chebfun(x -> F(x), [-1, 1])
        x = 0.9 .* linspace(-1, 1, 20)
        err = norm(f(x) .- F.(x), Inf)
        tol = 1e2 * eps() * vscale(f)
        @test err < tol

        p2 = chebfunpref()
        st = p2.blowupPrefs.defaultSingType
        @test all(s -> s == "pole", st isa AbstractString ? [st] : st)

        @test blowup(2; nargout = 1) == 1

        @test blowup(; nargout = 1) == 2

        F = x -> 1 / sqrt(x + 1)
        f = chebfun(x -> F(x), [-1, 1])
        x = 0.9 .* linspace(-1, 1, 20)
        err = norm(f(x) .- F.(x), Inf)
        tol = 1e2 * eps() * vscale(f)
        @test err < tol

        @test blowup("off"; nargout = 1) == 2

        @test blowup(; nargout = 1) == 0

    finally
        # Return to default settings (also if an error was thrown):
        chebfunpref_setDefaults(p)
        warning_set("CHEBFUN:blowup:deprecated", warnState)
    end
end
