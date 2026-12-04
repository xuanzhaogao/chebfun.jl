# Tests for @chebfun/disp.m, display.m and dispData.m (there are no MATLAB
# test files).  The expected strings are the output of MATLAB R2025a's
# disp(f) in "format compact".
using ChebfunCore, Chebfun1D, Test

_disp_str(f) = sprint(disp, f)

@testset "chebfun/disp" begin
    @test _disp_str(chebfun(sin)) ==
          "   chebfun column (1 smooth piece)\n" *
          "       interval       length     endpoint values  \n" *
          "[      -1,       1]       14     -0.84     0.84 \n" *
          "vertical scale = 0.84 \n"

    @test _disp_str(transpose(chebfun(sin))) ==
          "   chebfun row (1 smooth piece)\n" *
          "       interval       length     endpoint values  \n" *
          "[      -1,       1]       14     -0.84     0.84 \n" *
          "vertical scale = 0.84 \n"

    @test _disp_str(chebfun()) == "   empty chebfun\n"

    @test _disp_str(chebfun(x -> exp(im * x))) ==
          "   chebfun column (1 smooth piece)\n" *
          "       interval       length     endpoint values  \n" *
          "[      -1,       1]       15     complex values \n" *
          "vertical scale =   1 \n"

    @test _disp_str(chebfun(x -> 0 * x)) ==
          "   chebfun column (1 smooth piece)\n" *
          "       interval       length     endpoint values  \n" *
          "[      -1,       1]        1         0        0 \n" *
          "vertical scale =   0 \n"

    # Exponents:
    f = chebfun(x -> (x + 2)^(-0.5) * sin(x), [-2, 7], "exps", [-0.5, 0])
    @test _disp_str(f) ==
          "   chebfun column (1 smooth piece)\n" *
          "       interval       length     endpoint values   endpoint exponents\n" *
          "[      -2,       7]       24      -Inf     0.22         [-0.5      0]  \n" *
          "vertical scale = Inf \n"

    # Delta functions:
    x = chebfun(x -> x)
    f = dirac(x - 0.5) + 2 * dirac(x)
    @test _disp_str(f) ==
          "   chebfun column (1 smooth piece)\n" *
          "       interval       length     endpoint values deltas\n" *
          "[      -1,       1]        1         0        0 \n" *
          "vertical scale =   0 \n" *
          "Delta functions:\n" *
          "       2       1\n" *
          "Locations:\n" *
          "       0     0.5\n"

    # Trig tech:
    f = chebfun(x -> cos(pi * x), "trig")
    @test _disp_str(f) ==
          "   chebfun column (1 smooth piece)\n" *
          "       interval       length     endpoint values trig\n" *
          "[      -1,       1]        3        -1       -1 \n" *
          "vertical scale =   1 \n"

    # A quasimatrix:
    f = [x abs(x)]
    @test isQuasi(f)
    @test _disp_str(f) ==
          "   chebfun column1 (1 smooth piece)\n" *
          "       interval       length     endpoint values  \n" *
          "[      -1,       1]        2        -1        1 \n" *
          "vertical scale =   1 \n" *
          "   chebfun column2 (2 smooth pieces)\n" *
          "       interval       length     endpoint values  \n" *
          "[      -1,       0]        2         1        0 \n" *
          "[       0,       1]        2         0        1 \n" *
          "vertical scale =   1    Total length = 4\n"

    # dispData:
    name, data = dispData(chebfun(sin))
    @test name == " " && data == Any[nothing]

    # The REPL display is the DISP text (without the final newline):
    @test sprint(show, MIME"text/plain"(), chebfun(sin)) == chop(_disp_str(chebfun(sin)))
end
