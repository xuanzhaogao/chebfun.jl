using Chebfun, Test
using Chebfun: VecOp

@testset "misc/quad2d" begin
    @test applicable(quad2d, (x, y) -> x + y, 0, 1, 0, 1)
    tol = 1e-12
    minreltol = 100 * eps()
    smooth = (x, y) -> exp(x + y)
    q, errbnd = quad2d(smooth, 0, 1, 0, 1, "AbsTol", tol, "RelTol", minreltol;
                      nargout=2)
    @test abs(q - expm1(1)^2) < tol
    @test 0 <= errbnd <= tol
    @test abs(q - 2.9524924420125105) < tol # MATLAB R2025a
    @test abs(quad2d(smooth, 0, 1, 0, 1, :abstol, tol, :reltol, minreltol,
                     :singular, false) - expm1(1)^2) < tol

    q = quad2d((x, y) -> x^2 + y, 0, 1, x -> -x, x -> x^2,
               "AbsTol", tol)
    @test abs(q - 23/60) < tol
    semicircle = VecOp(x -> sqrt.(1 .- x.^2))
    q = quad2d((x, y) -> 1.0, -1, 1, x -> -sqrt(1 - x^2), semicircle,
               "AbsTol", 1e-11)
    @test abs(q - pi) < 1e-11

    q, errbnd = quad2d((x, y) -> 1 / sqrt(x * (1 - y)), 0, 1, 0, 1,
                      "AbsTol", 1e-10; nargout=2)
    @test abs(q - 4) < 1e-10
    @test 0 <= errbnd <= 1e-10
    @test abs(quad2d((x, y) -> x + im*y, 0, 1, 0, 1) - (1 + im)/2) < tol

    calls = Ref(0)
    f = VecOp((X, Y) -> begin
        calls[] += 1
        exp.(-(X.^2 .+ Y.^2 .+ cos.(4 .* X .* Y)))
    end)
    q, errbnd = @test_logs (:warn, r"maximum number of function evaluations") quad2d(
        f, -1, 1, -1, 1, "AbsTol", tol, "MaxFunEvals", 4, "FailurePlot", true;
        nargout=2)
    @test calls[] == 4
    @test abs(q - 1.3999142571399594) < tol # MATLAB after the same tiling
    @test abs(errbnd - 0.011382473949160683) < tol
    q, errbnd = quad2d(f, -1, 1, -1, 1; nargout=2)
    @test abs(q - 1.3998881317652829) < tol # MATLAB with explicit Julia defaults
    @test 0 <= errbnd <= max(1e-10, 1e-6 * abs(q))
end
