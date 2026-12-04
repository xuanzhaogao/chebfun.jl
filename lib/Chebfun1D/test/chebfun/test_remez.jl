# (No MATLAB test exists for the obsolete @chebfun/remez.m; check that it
# forwards to minimax as in MATLAB.)
using ChebfunCore, Chebfun1D, Test
using ChebfunCore: warning_off, warning_on

@testset "chebfun/remez" begin
    warning_off("CHEBFUN:CHEBFUN:remez")
    f = chebfun(exp)
    p1, err1, status1 = remez(f, 5; nargout = 3)
    p2, err2, status2 = minimax(f, 5; nargout = 3)
    @test err1 == err2
    @test p1(0.3) == p2(0.3)
    p, q, r, err, status = remez(f, 2, 2; nargout = 5)
    _, _, r2, err2 = minimax(f, 2, 2; nargout = 5)
    @test err == err2
    @test r(0.3) == r2(0.3)
    warning_on("CHEBFUN:CHEBFUN:remez")
end
