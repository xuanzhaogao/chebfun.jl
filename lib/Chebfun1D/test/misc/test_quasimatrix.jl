# Tests for quasimatrix.m and the quasimatrix utilities (numColumns, numel,
# isQuasi, size, length, cheb2quasi, quasi2cheb, cheb2cell, num2cell,
# transpose, vscale, hscale, ishappy, dimCheck).  There is no MATLAB test file;
# the expected values follow the MATLAB documentation and MATLAB R2025a.
using ChebfunCore, Chebfun1D, Test, LinearAlgebra

@testset "misc/quasimatrix" begin
    # CHEBFUNs created via the constructor are array-valued:
    f = chebfun(x -> [sin(x), abs(x)], "splitting", "on")
    @test !isQuasi(f) && numColumns(f) == 2 && numel(f) == 1

    # If you want to construct a quasimatrix directly:
    Q = quasimatrix(x -> [sin(x), abs(x)], "splitting", "on")
    @test isQuasi(Q) && numColumns(Q) == 2 && numel(Q) == 2
    @test size(Q) == size(f) == (Inf, 2)
    @test size(Q, 1) == Inf && size(Q, 2) == 2 && size(Q, 3) == 1
    @test_throws ChebfunError size(Q, 1.5)

    # HORZCAT of CHEBFUNs with the same domain gives an array-valued result:
    x = chebfun(x -> x)
    @test !isQuasi([sin(x) cos(x)])
    # HORZCAT of CHEBFUNs with different breakpoints gives a quasimatrix:
    @test isQuasi([sin(x) abs(x)])

    # cheb2quasi / quasi2cheb round trip:
    G = cheb2quasi(f)
    @test isQuasi(G) && numColumns(G) == 2
    @test G.columns[2].domain == f.domain
    F = quasi2cheb(G)
    @test !isQuasi(F) && numColumns(F) == 2
    @test norm(feval(F, [-0.3, 0.6]) - feval(f, [-0.3, 0.6]), Inf) < 10eps()
    F, isArrayValued = quasi2cheb([sin(x) abs(x)]; nargout = 2)
    @test isArrayValued && F.domain == [-1, 0, 1]
    # A single column is never a quasimatrix:
    @test cheb2quasi(chebfun(sin)) isa ChebFun
    @test quasimatrix(sin) isa ChebFun

    # Cells:
    C = cheb2cell(Q)
    @test size(C) == (1, 2) && C[2].domain == f.domain
    C = num2cell(transpose(f))
    @test size(C) == (2, 1) && C[1].isTransposed
    @test quasimatrix(Any[chebfun(sin), 3]) isa Quasimatrix
    @test_throws ChebfunError cell2quasi(chebfun(sin))
    @test_throws ChebfunError cell2quasi(Any[1, 2])
    @test_throws ChebfunError cell2quasi(Any[chebfun(sin), chebfun(sin, [0, 1])])

    # Queries on quasimatrices:
    @test length(Q) == maximum(length(c) for c in Q.columns)
    @test vscale(Q) == max(vscale(Q.columns[1]), vscale(Q.columns[2]))
    @test vscale(cheb2quasi(chebfun(x -> [x, -3x]))) == 3
    @test hscale(Q) == 1.0
    @test ishappy(Q)
    @test isreal(Q) && isfinite(Q) && !isnan(Q) && !isinf(Q)
    @test iszero(Q) == [false false]
    @test dimCheck(Q, f) == 1 && dimCheck(Q, chebfun(sin)) == -1
    @test_throws ChebfunError dimCheck(Q, chebfun(x -> [x, x, x]))
    @test dimCheck(Q, chebfun(x -> [x, x, x]), 1) == 0

    # Transposes:
    Qt = transpose(Q)
    @test isQuasi(Qt) && size(Qt) == (2, Inf) && all(c -> c.isTransposed, Qt.columns)
    @test size(Q') == (2, Inf)
    @test size(permute(Q, [2, 1])) == (2, Inf)

    # Flips of quasimatrices reverse the columns:
    R = fliplr(Q)
    @test R.columns[1] === Q.columns[2] && R.columns[2] === Q.columns[1]
    R = flipud(Qt)
    @test R.columns[1].domain == Q.columns[2].domain && R.columns[1].isTransposed

    # Lengths of the pieces:
    g = chebfun(x -> abs(x - 0.1), "splitting", "on")
    len, lenFuns = length(g; nargout = 2)
    @test len == 4 && lenFuns == [2, 2]
    len, lenFuns = length(transpose(g); nargout = 2)
    @test lenFuns == [2 2]
    @test length(f; nargout = 2)[2] === NaN

    # vscale with breakpoint values:
    h = chebfun(x -> x^2, [-1, 0, 1])
    pv = copy(h.pointValues); pv[2] = 3; h.pointValues = pv
    @test vscale(h) == 1 && vscale(h, "sup") == 3 && vscale(h, "ess-sup") == 1
    @test isempty(vscale(chebfun()))
end
