# Port of tests/misc/test_splitting.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random
using ChebfunCore: linspace, warning_off, warning_state, warning_set

# (MATLAB `splitting()` used in an expression has nargout = 1: here
# `splitting(...; nargout = 1)` returns the previous state, "on" or "off".)

@testset "misc/splitting" begin
    pref = chebfunpref()

    # Store current global state.
    p = chebfunpref()
    chebfunpref_setDefaults("factory")

    warnState = warning_state("CHEBFUN:splitting:deprecated")
    warning_off("CHEBFUN:splitting:deprecated")

    try
        # Testing takes place inside this TRY FINALLY.

        @test splitting(; nargout = 1) == "off"

        @test splitting("on"; nargout = 1) == "off"

        @test splitting(; nargout = 1) == "on"

        F = x -> cos(pi * x) * sign(x)
        f = chebfun(x -> F(x), [-1, 1])
        x = linspace(-1, 1, 20)
        err = norm(f(x) .- F.(x), Inf)
        # (MATLAB: numel(f.domain > 1) && err < 1e-5, where the numel is
        # nonzero, i.e. true.)
        @test length(f.domain .> 1) != 0 && err < 1e-5

        @test splitting("off"; nargout = 1) == "on"

        @test splitting(; nargout = 1) == "off"

    finally
        # Return to default settings (also if an error was thrown):
        chebfunpref_setDefaults(p)
        warning_set("CHEBFUN:splitting:deprecated", warnState)
    end
end
