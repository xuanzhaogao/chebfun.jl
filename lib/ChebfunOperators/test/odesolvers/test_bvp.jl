# bvpinit, bvp4c, bvp5c on MATLAB documentation examples; reference values
# (mesh sizes, solution values) from MATLAB R2025a.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra, SpecialFunctions
using ChebfunOperators: bvpinit, bvp4c, bvp5c, bvpset, deval
using ChebfunCore: isfield

BV_twoode(x, y) = [y[2]; -abs(y[1])]
BV_twobc(ya, yb) = [ya[1]; yb[1] + 2]
BV_mat4ode(x, y, l) = [y[2]; -(l[1] - 2 * 5 * cos(2x)) * y[1]]
BV_mat4bc(ya, yb, l) = [ya[2]; yb[2]; ya[1] - 1]
BV_mat4init(x) = [cos(4x); -4sin(4x)]
const BV_EPS = 0.01
BV_shockode(x, y) = [y[2]; -x * y[2] / BV_EPS]
BV_shockbc(ya, yb) = [ya[1] + 2; yb[1]]
BV_shockexact(x) = -1 + erf(x / sqrt(2BV_EPS)) / erf(1 / sqrt(2BV_EPS))

@testset "odesolvers/bvp" begin
    init = bvpinit(range(0, 4, length = 5), [1, 0])
    @test init.solver == "bvpinit" && size(init.x) == (1, 5) && size(init.y) == (2, 5)
    init = bvpinit(range(0, pi, length = 10), BV_mat4init, 15)
    @test init.parameters == [15.0] && init.y[:, 2] ≈ BV_mat4init(pi / 9)

    # y'' + |y| = 0, y(0) = 0, y(4) = -2: two solutions
    # MATLAB bvp4c: N = 22, y'(0) = 2.0668960329092649, maxres 7.9453e-4;
    # second solution: N = 10, y'(0) = -0.073309956356417086
    sol = bvp4c(BV_twoode, BV_twobc, bvpinit(range(0, 4, length = 5), [1, 0]))
    @test sol.solver == "bvp4c"
    @test abs(length(sol.x) - 22) <= 3
    @test abs(sol.y[2, 1] - 2.0668960329092649) < 1e-5
    @test sol.stats.maxres < 1e-3
    @test vec(deval(sol, [1, 2, 3], 1)) ≈ [1.7391822714943199, 1.8794659029620255, 0.29187221339682723] rtol = 1e-4
    @test sol.yp[:, 1] ≈ BV_twoode(0.0, sol.y[:, 1])
    sol = bvp4c(BV_twoode, BV_twobc, bvpinit(range(0, 4, length = 5), [-1, 0]))
    @test length(sol.x) == 10
    @test abs(sol.y[2, 1] + 0.073309956356417086) < 1e-12
    @test vec(deval(sol, [1, 2, 3], 1)) ≈ [-0.08614865739958355, -0.26584778312121832, -0.73424543036068701] rtol = 1e-11
    # tight tolerances: MATLAB N = 359, y'(0) = 2.0665817271667071
    sol = bvp4c(BV_twoode, BV_twobc, bvpinit(range(0, 4, length = 5), [1, 0]),
                bvpset("RelTol", 1e-8, "AbsTol", 1e-10))
    @test abs(length(sol.x) - 359) <= 10
    @test abs(sol.y[2, 1] - 2.0665817271667071) < 1e-12
    v, vp = deval(sol, [1.0, 2.0]; nargout = 2)
    @test vp[1, :] ≈ v[2, :] rtol = 1e-6

    # Mathieu equation eigenvalue (unknown parameter): MATLAB lambda = 17.097340187314806, N = 37
    sol = bvp4c(BV_mat4ode, BV_mat4bc, bvpinit(range(0, pi, length = 10), BV_mat4init, 15))
    @test length(sol.x) == 37
    @test abs(sol.parameters[1] - 17.097340187314806) < 1e-5
    @test abs(sol.parameters[1] - 17.0965816) < 1e-3          # true eigenvalue

    # Shock layer eps*y'' + x*y' = 0 (MATLAB: N = 57 / 291 with RelTol 1e-6)
    sol = bvp4c(BV_shockode, BV_shockbc, bvpinit([-1, 0, 1], [1, 0]))
    @test length(sol.x) == 57
    @test abs(deval(sol, 0)[2] - 7.9791149540164419) < 1e-9
    xx = collect(range(-1, 1, length = 101))
    @test maximum(abs.(vec(deval(sol, xx, 1)) .- BV_shockexact.(xx))) < 1e-2
    sol = bvp4c(BV_shockode, BV_shockbc, bvpinit([-1, 0, 1], [1, 0]), bvpset("RelTol", 1e-6, "AbsTol", 1e-8))
    @test length(sol.x) == 291
    @test abs(deval(sol, 0)[2] - 7.9788457283999739) < 1e-9
    @test maximum(abs.(vec(deval(sol, xx, 1)) .- BV_shockexact.(xx))) < 1e-5

    # Analytic Jacobians give the same solution
    fj(x, y) = [0.0 1.0; 0.0 -x / BV_EPS]
    bj(ya, yb) = ([1.0 0.0; 0.0 0.0], [0.0 0.0; 1.0 0.0])
    sol2 = bvp4c(BV_shockode, BV_shockbc, bvpinit([-1, 0, 1], [1, 0]),
                 bvpset("FJacobian", fj, "BCJacobian", bj, "RelTol", 1e-6, "AbsTol", 1e-8))
    @test abs(deval(sol2, 0)[2] - 7.9788457283999739) < 1e-7

    # bvp5c (MATLAB: N = 12, 6, 25, 39, 116, 71)
    sol = bvp5c(BV_twoode, BV_twobc, bvpinit(range(0, 4, length = 5), [1, 0]))
    @test sol.solver == "bvp5c" && isfield(sol.idata, :ymid) && isfield(sol.idata, :yp)
    @test abs(length(sol.x) - 12) <= 3
    @test abs(sol.y[2, 1] - 2.0665817236246391) < 1e-3
    sol = bvp5c(BV_twoode, BV_twobc, bvpinit(range(0, 4, length = 5), [-1, 0]))
    @test length(sol.x) == 6
    @test vec(deval(sol, [1, 2, 3], 1)) ≈ [-0.086124473242755462, -0.26579684533736542, -0.73417389859678228] rtol = 1e-11
    sol = bvp5c(BV_mat4ode, BV_mat4bc, bvpinit(range(0, pi, length = 10), BV_mat4init, 15))
    @test abs(length(sol.x) - 25) <= 3
    @test abs(sol.parameters[1] - 17.096608451147496) < 1e-4
    sol = bvp5c(BV_shockode, BV_shockbc, bvpinit([-1, 0, 1], [1, 0]))
    @test length(sol.x) == 39
    @test abs(deval(sol, 0)[2] - 7.9788482327026324) < 1e-9
    sol = bvp5c(BV_shockode, BV_shockbc, bvpinit([-1, 0, 1], [1, 0]), bvpset("RelTol", 1e-6, "AbsTol", 1e-8))
    @test length(sol.x) == 116
    @test abs(deval(sol, 0)[2] - 7.97884561079145) < 1e-9
    @test maximum(abs.(vec(deval(sol, xx, 1)) .- BV_shockexact.(xx))) < 1e-6
    sol = bvp5c(BV_twoode, BV_twobc, bvpinit(range(0, 4, length = 5), [1, 0]),
                bvpset("RelTol", 1e-8, "AbsTol", 1e-10))
    @test abs(length(sol.x) - 71) <= 5
    @test abs(sol.y[2, 1] - 2.0665817236246391) < 1e-8

    # errors
    @test_throws ChebfunError bvpinit([1.0], [0, 0])
    @test_throws ChebfunError deval(sol, 5.0)
end
