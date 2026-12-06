using ChebfunCore, Test
using ChebfunCore: VecOp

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

    roundoff_calls = Ref(0)
    roundoff_integrand = VecOp((X, Y) -> begin
        roundoff_calls[] += 1
        smooth.(X, Y)
    end)
    q, errbnd = quad2d(roundoff_integrand, 0, 1, 0, 1, "AbsTol", 0; nargout=2)
    @test abs(q - expm1(1)^2) < tol
    # MATLAB R2025a stops at the roundoff floor after 20 calls.
    @test roundoff_calls[] == 20
    # The estimate subtracts two quadrature sums. Allow roundoff on the
    # integral's scale because the BLAS reductions round differently.
    @test abs(errbnd - 4.57e-14) < 8eps() * abs(q)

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

    # The first four tiles barely sample this narrow peak.
    gaussian = (x, y) -> exp(-10000 * ((x - 0.76)^2 + (y - 0.76)^2))
    q, errbnd = quad2d(gaussian, 0, 1, 0, 1, "AbsTol", 1e-8; nargout=2)
    @test abs(q - pi/10000) < 1e-8  # The omitted Gaussian tails are negligible.
    @test abs(q - 0.00031415928952048972) < tol  # MATLAB R2025a
    @test 0 <= errbnd <= 1e-8

    sampled_boundary = Ref(false)
    corner = VecOp((X, Y) -> begin
        sampled_boundary[] |= any(x -> x == 0 || x == 1, X) ||
                              any(y -> y == 0 || y == 1, Y)
        ((1 .- X) .+ (1 .- Y)).^(-1.4)
    end)
    q, errbnd = @test_logs (:warn, r"tile could not be subdivided") quad2d(
        corner, 0, 1, 0, 1, "AbsTol", 1e-8; nargout=2)
    @test !sampled_boundary[]
    @test abs(q - (2 - 2^0.6)/(0.4*0.6)) < 1e-8
    @test abs(q - 2.0178476406079153) < 1e-8  # MATLAB R2025a
    @test 0 <= errbnd <= 1e-8

    @test abs(quad2d((x, y) -> x + im*y, 0, 1, 0, 1) - (1 + im)/2) < tol
    batch_types = Type[]
    late_complex = VecOp((X, Y) -> begin
        F = ((x, y) -> exp(-3x + y) + (x < 1e-4 ? 1e8im*(1e-4 - x)^2 : 0.0)).(X, Y)
        push!(batch_types, eltype(F))
        F
    end)
    q, errbnd = quad2d(late_complex, 0, 1, 0, 1, "AbsTol", 1e-10; nargout=2)
    @test first(batch_types) <: Real
    @test any(T -> !(T <: Real), batch_types)
    @test abs(q - (-expm1(-3)*expm1(1)/3 + im*1e-4/3)) < 1e-10
    @test 0 <= errbnd <= 1e-10

    calls = Tuple{Int,Int}[]
    f = VecOp((X, Y) -> begin
        push!(calls, size(X))
        exp.(-(X.^2 .+ Y.^2 .+ cos.(4 .* X .* Y)))
    end)
    q, errbnd = @test_logs (:warn, r"maximum number of function evaluations") quad2d(
        f, -1, 1, -1, 1, "AbsTol", tol, "MaxFunEvals", 4, "FailurePlot", true;
        nargout=2)
    @test calls == [(14, 14), (2, 3), (14, 14), (14, 14)]
    @test abs(q - 1.3999403732583133) < tol # MATLAB R2025a, MaxFunEvals=4
    @test abs(errbnd - 0.022761960907387888) < tol
    q, errbnd = quad2d(f, -1, 1, -1, 1; nargout=2)
    @test abs(q - 1.3998881317652829) < tol # MATLAB with explicit Julia defaults
    @test 0 <= errbnd <= max(1e-10, 1e-6 * abs(q))
end
