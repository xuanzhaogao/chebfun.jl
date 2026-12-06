# ode45, ode23, ode113: analytic solutions and MATLAB R2025a reference values
# (step statistics and y(end) of sol = solver(f, tspan, y0[, opts])).
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra, SpecialFunctions
using ChebfunOperators: odeset, deval, ode45, ode23, ode113, ode78, ode89

NS_lv(t, y) = [y[1] * (1 - 0.01 * y[2]); y[2] * (-1 + 0.02 * y[1])]
NS_vdp1(t, y) = [y[2]; (1 - y[1]^2) * y[2] - y[1]]
NS_airy(t, y) = [y[2]; t * y[1]]
NS_expo(t, y) = -y
const NS_PROBS = Dict(
    "lv" => (NS_lv, [0, 15], [20.0, 20.0]),
    "vdp1" => (NS_vdp1, [0, 20], [2.0, 0.0]),
    "airy" => (NS_airy, [0, -10], [0.355028053887817239, -0.258819403792806798]),
    "expo" => (NS_expo, [0, 10], [1.0]))
const NS_TIGHT = odeset("RelTol", 1e-8, "AbsTol", 1e-10)

# (solver, problem, 1 = default tolerances / 2 = RelTol 1e-8 AbsTol 1e-10,
#  [nsteps, nfailed, nfevals], y(end)) from MATLAB R2025a
const NS_REF = [
    ("ode45", "lv", 1, [24, 5, 175], [18.346475770265961, 20.089970989954299]),
    ("ode45", "lv", 2, [198, 2, 1201], [19.68420237790199, 20.24181031848698]),
    ("ode45", "vdp1", 1, [59, 10, 415], [2.0172311816022921, 0.040392947743385393]),
    ("ode45", "vdp1", 2, [493, 17, 3061], [2.0081497599123757, -0.042508899186010904]),
    ("ode45", "airy", 1, [27, 0, 163], [0.039107609330940818, 0.99636650759820367]),
    ("ode45", "airy", 2, [318, 2, 1921], [0.040241237540062091, 0.99626503293441926]),
    ("ode45", "expo", 1, [13, 0, 79], [4.5600330664050866e-05]),
    ("ode45", "expo", 2, [98, 0, 589], [4.5399939524467682e-05]),
    ("ode23", "lv", 1, [76, 6, 247], [19.413170714331081, 20.197871181602569]),
    ("ode23", "lv", 2, [3532, 0, 10597], [19.684199905855575, 20.241810167937825]),
    ("ode23", "vdp1", 1, [161, 21, 547], [2.0076060209199773, -0.045207494682892257]),
    ("ode23", "vdp1", 2, [7587, 0, 22762], [2.0081497572135434, -0.042508887246208667]),
    ("ode23", "airy", 1, [103, 18, 364], [0.038914989661478896, 0.98623775366237498]),
    ("ode23", "airy", 2, [5255, 0, 15766], [0.040241232392146359, 0.99626495145699345]),
    ("ode23", "expo", 1, [29, 0, 88], [4.3747528671410475e-05]),
    ("ode23", "expo", 2, [1135, 0, 3406], [4.5399825626798784e-05]),
    ("ode113", "lv", 1, [80, 3, 164], [19.474085516704246, 20.27179622640833]),
    ("ode113", "lv", 2, [251, 4, 507], [19.684201585560196, 20.24181041275061]),
    ("ode113", "vdp1", 1, [175, 12, 363], [2.0077671271024404, -0.051000917704959674]),
    ("ode113", "vdp1", 2, [520, 10, 1051], [2.0081497732390132, -0.042508954830666482]),
    ("ode113", "airy", 1, [56, 4, 117], [0.038831724415814062, 1.0010495192610707]),
    ("ode113", "airy", 2, [156, 4, 317], [0.040241244556112075, 0.99626506791316072]),
    ("ode113", "expo", 1, [28, 1, 58], [4.5390182541832464e-05]),
    ("ode113", "expo", 2, [69, 0, 139], [4.5399969792778157e-05]),
]
const NS_SOLVERS = Dict("ode45" => ode45, "ode23" => ode23, "ode113" => ode113)

@testset "odesolvers/nonstiff" begin
    @testset "MATLAB reference: $s $p $q" for (s, p, q, st, yend) in NS_REF
        f, tspan, y0 = NS_PROBS[p]
        sol = NS_SOLVERS[s](f, tspan, y0, q == 1 ? nothing : NS_TIGHT)
        # identical step-size selection: same number of steps/failures/evaluations
        @test sol.stats.nsteps == st[1]
        @test sol.stats.nfailed == st[2]
        @test sol.stats.nfevals == st[3]
        @test norm(sol.y[:, end] - yend, Inf) <= 1e-9 * norm(yend, Inf)
        @test sol.solver == s
        @test size(sol.x) == (1, st[1] + 1)
    end

    @testset "analytic solutions: $s" for s in ("ode45", "ode23", "ode113")
        solver = NS_SOLVERS[s]
        for (opts, tol) in ((nothing, 1e-2), (NS_TIGHT, 1e-6))
            # y' = -y
            sol = solver(NS_expo, [0, 10], 1.0, opts)
            @test abs(sol.y[1, end] - exp(-10)) <= tol * exp(-10) * 10
            # Airy: y = Ai(t)
            f, tspan, y0 = NS_PROBS["airy"]
            sol = solver(f, tspan, y0, opts)
            @test abs(sol.y[1, end] - airyai(-10.0)) <= tol
            @test abs(sol.y[2, end] - airyaiprime(-10.0)) <= 10 * tol
            # Lotka-Volterra invariant
            V(y) = 0.02 * y[1] - log(y[1]) + 0.01 * y[2] - log(y[2])
            f, tspan, y0 = NS_PROBS["lv"]
            sol = solver(f, tspan, y0, opts)
            @test abs(V(sol.y[:, end]) - V(y0)) <= 5 * tol * abs(V(y0))
            # dense output is accurate between the steps
            sol = solver(NS_expo, [0, 2], 1.0, opts)
            tt = collect(range(0, 2, length = 37))
            @test maximum(abs.(vec(deval(sol, tt)) .- exp.(-tt))) <= 5 * tol
            yv, ypv = deval(sol, tt; nargout = 2)
            @test maximum(abs.(vec(ypv) .+ exp.(-tt))) <= 50 * tol
            @test deval(sol, vec(sol.x)) == sol.y
            @test deval(tt, sol, 1) == deval(sol, tt)
        end
    end

    @testset "output modes" begin
        # Refine: MATLAB gives 41 (ode45, Refine = 4), 12 (ode23), 15 (ode113) points
        @test length(ode45(NS_expo, [0, 2], 1; nargout = 2)[1]) == 41
        @test length(ode23(NS_expo, [0, 2], 1; nargout = 2)[1]) == 12
        @test length(ode113(NS_expo, [0, 2], 1; nargout = 2)[1]) == 15
        t, y = ode45(NS_expo, [0, 2], 1, odeset("Refine", 1); nargout = 2)
        @test length(t) == 11
        # output at the requested points (MATLAB: 1 0.60653055652934063
        # 0.36787948667802506 0.1353353167184872)
        t, y = ode45(NS_expo, [0, 0.5, 1, 2], 1; nargout = 2)
        @test t == [0, 0.5, 1, 2]
        @test y ≈ [1, 0.60653055652934063, 0.36787948667802506, 0.1353353167184872] rtol = 1e-14
        # y is N x neq
        t, y = ode45(NS_vdp1, [0, 1], [2.0, 0.0]; nargout = 2)
        @test size(y) == (length(t), 2)
        # reversed time direction
        sol = ode45(NS_expo, [1, 0], exp(-1.0), NS_TIGHT)
        @test abs(sol.y[1, end] - 1) < 1e-7
        @test abs(deval(sol, 0.5)[1] - exp(-0.5)) < 1e-7
        # extra parameters are passed on to the ODE function
        sol = ode45((t, y, k) -> -k * y, [0, 1], 1.0, NS_TIGHT, 2.0)
        @test abs(sol.y[1, end] - exp(-2)) < 1e-8
        # OutputFcn receives init / steps / done
        calls = String[]
        npts = Ref(0)
        ofun = (t, y, flag) -> (push!(calls, flag); flag == "" && (npts[] += length(t)); false)
        ode45(NS_expo, [0, 0.5, 1], 1.0, odeset("OutputFcn", ofun); nargout = 2)
        @test calls[1] == "init" && calls[end] == "done" && npts[] == 2
        # OutputFcn returning true stops the integration
        t, y = ode45(NS_expo, [0, 10], 1.0, odeset("OutputFcn", (t, y, f) -> (f == "" && t[end] > 1)); nargout = 2)
        @test 1 < t[end] < 10
    end

    @testset "options" begin
        # nonsingular constant mass matrix: 2 y' = -y
        sol = ode45((t, y) -> -y, [0, 1], 1.0, odeset("Mass", 2.0, "RelTol", 1e-8, "AbsTol", 1e-10))
        @test abs(sol.y[1, end] - exp(-0.5)) < 1e-8
        # time-dependent mass M(t) = (1 + t)
        sol = ode45((t, y) -> -y, [0, 1], 1.0, odeset("Mass", t -> 1 + t, "MStateDependence", "none",
                                                      "RelTol", 1e-8, "AbsTol", 1e-10))
        @test abs(sol.y[1, end] - 0.5) < 1e-8
        # MaxStep and InitialStep
        sol = ode45(NS_expo, [0, 1], 1.0, odeset("MaxStep", 0.01))
        @test maximum(diff(vec(sol.x))) <= 0.01 * (1 + 1e-12)
        sol = ode45(NS_expo, [0, 1], 1.0, odeset("InitialStep", 1e-4))
        @test sol.x[2] ≈ 1e-4
        # NonNegative keeps the solution nonnegative
        sol = ode45((t, y) -> -1.0, [0, 2], 1.0, odeset("NonNegative", 1))
        @test all(sol.y .>= 0)
        @test abs(sol.y[1, end]) < 1e-6
        # vector AbsTol and NormControl
        sol = ode45(NS_vdp1, [0, 2], [2.0, 0.0], odeset("AbsTol", [1e-8, 1e-8], "RelTol", 1e-6))
        sol2 = ode45(NS_vdp1, [0, 2], [2.0, 0.0], odeset("NormControl", "on", "RelTol", 1e-6, "AbsTol", 1e-8))
        @test norm(sol.y[:, end] - sol2.y[:, end]) < 1e-4
        # RelTol increased to 100 eps with a warning
        sol = (@test_logs (:warn,) match_mode = :any ode23(NS_expo, [0, 0.01], 1.0, odeset("RelTol", 1e-20)))
        @test sol.stats.nsteps > 0
        # complex-valued problems
        sol = ode45((t, y) -> im * y, [0, pi], 1.0 + 0im, NS_TIGHT)
        @test abs(sol.y[1, end] + 1) < 1e-7
        # errors
        @test_throws ChebfunError ode45(NS_expo, [0, 0], 1.0)
        @test_throws ChebfunError ode45(NS_expo, [0, 2, 1], 1.0)
        @test_throws ChebfunError ode45((t, y) -> [1.0, 2.0], [0, 1], 1.0)
    end

    @testset "promoted mass matrix" begin
        time_types = Set{DataType}()
        rhs = (t, y) -> (push!(time_types, typeof(t)); -y)
        opts = odeset(NS_TIGHT, "Mass", fill(BigFloat(2), 1, 1))
        sol = ode45(rhs, [0.0, 1.0], 1.0, opts)
        @test time_types == Set([Float64, BigFloat])
        # The pre-latency solver's mesh and endpoint for 2y' = -y.
        @test reinterpret(UInt64, vec(sol.x)) == [
            0x0000000000000000, 0x3fa493cec2631f19, 0x3fc1f1c07d659493,
            0x3fcebe8d4a326160, 0x3fd5c5ad0b7f9717, 0x3fdc2c1371e5fd7d,
            0x3fe1493cec2631f2, 0x3fe47c701f596525, 0x3fe7afa3528c9858,
            0x3feae2d685bfcb8c, 0x3fee1609b8f2febf, 0x3ff0000000000000,
        ]
        @test sol.y[1, end] === 0.606530659738563
    end

    @testset "terminal event with promoted mass matrix" begin
        te = 1e-5
        opts = odeset("RelTol", 1e-12, "AbsTol", 1e-13, "Mass", fill(BigFloat(2), 1, 1),
                      "Events", (t, y) -> ([t - te], [1], [1]))
        for solver in (ode78, ode89)
            sol = solver((t, y) -> -100y, [0.0, 1.0], 1.0, opts)
            @test sol.x[end] === sol.xe[end] === te
            @test sol.y[end] === sol.ye[end] === 0.9995001249791693
        end
    end
end
