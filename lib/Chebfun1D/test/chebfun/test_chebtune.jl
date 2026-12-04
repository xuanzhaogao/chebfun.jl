# Tests for @chebfun/chebtune.m and @chebfun/why.m (there are no MATLAB test
# files).
using ChebfunCore, Chebfun1D, Test

@testset "chebfun/chebtune" begin
    warning_off("CHEBFUN:CHEBFUN:chebtune:unsupportedPlatform")
    try
        Fc0 = 22050
        # A constant 0 is the tone c'' (523.25 Hz) on both channels.
        s, Fc = chebtune(chebfun(0), 1; nargout = 2)
        n = floor(Int, 1 * Fc0 / 75) * 75
        @test Fc == Fc0 && size(s) == (n + 5000, 2)
        @test s[:, 1] == s[:, 2]
        k = 1000
        @test abs(s[k, 1] - 0.5 * sin(2pi * k * 523.25 / Fc0)) < 1e-10
        @test all(s[n+1:end, :] .== 0)
        # Several columns are spread over the stereo panorama; d >= 0.5 s.
        s = chebtune(chebfun(x -> [9 + 6sin(46x), 7 + 10sin(4x)]), 0.1; nargout = 1)
        @test size(s) == (floor(Int, 0.5 * Fc0 / 75) * 75 + 5000, 2)
        @test chebtune(chebfun(sin)) === nothing
    finally
        warning_on("CHEBFUN:CHEBFUN:chebtune:unsupportedPlatform")
    end
end

@testset "chebfun/why" begin
    f = chebfun(sin)
    out = mktemp() do path, io
        redirect_stdout(io) do
            why(f, 3)
            why(f, 99)
        end
        close(io)
        read(path, String)
    end
    @test out == "Porque o Nick disse!\nGood question!\n"
end
