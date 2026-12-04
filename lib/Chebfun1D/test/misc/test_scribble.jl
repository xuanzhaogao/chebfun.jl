# Port of tests/misc/test_scribble.m.
using ChebfunCore, Chebfun1D, Test

@testset "misc/scribble" begin
    # To pass, this call to scribble() must not crash or generate any warnings.
    c = "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789.,;:?!'\"`_ )([]{}-+*/^=<>\\|%#~@\$&"
    lw0 = lastwarn()
    s = scribble(c)
    lw = lastwarn()
    @test lw == lw0 || lw[2] != "CHEBFUN:scribble:unknownchar"
    @test s isa ChebFun

    # (Extra checks.)  One linear piece per stroke, on [-1, 1], in the box
    # [-1, 1] x [0, 1]:
    @test Chebfun1D.domain(s)[[1, end]] == [-1, 1]
    @test all(length(fn) <= 2 for fn in s.funs)
    v = s(ChebfunCore.linspace(-1, 1, 1001))
    @test all(-1.1 .<= real.(v) .<= 1.1) && all(-0.2 .<= imag.(v) .<= 1.01)
    # 'L' is the strokes 1i -> 0 -> .8 in character 1 of 1 (scaled by 2/1):
    L = scribble("L")
    @test length(L.funs) == 2
    @test L(-1) ≈ -1 + 2im && L(0) ≈ -1 + 0im && L(1) ≈ 0.6 + 0im
    @test Chebfun1D.domain(scribble("L", [0, 2]))[[1, end]] == [0, 2]
    # Unknown characters are skipped with a warning:
    ChebfunCore.warning_off("CHEBFUN:scribble:unknownChar")
    @test length(scribble("L§").funs) == 2
    ChebfunCore.warning_on("CHEBFUN:scribble:unknownChar")
end
