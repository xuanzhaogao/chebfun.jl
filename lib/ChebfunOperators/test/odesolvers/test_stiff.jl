# ode15s and ode23t: stiff problems, DAEs with a singular mass matrix,
# method of lines with mass matrix (as in pde15s/pde23t); MATLAB R2025a
# reference statistics [nsteps, nfailed, nfevals(, npds, ndecomps, nsolves)].
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra
using ChebfunOperators: odeset, deval, ode15s, ode23t

ST_lv(t, y) = [y[1] * (1 - 0.01 * y[2]); y[2] * (-1 + 0.02 * y[1])]
ST_vdp1(t, y) = [y[2]; (1 - y[1]^2) * y[2] - y[1]]
ST_airy(t, y) = [y[2]; t * y[1]]
ST_expo(t, y) = -y
ST_vdp1000(t, y) = [y[2]; 1000 * (1 - y[1]^2) * y[2] - y[1]]
ST_rober(t, y) = [-0.04y[1] + 1e4 * y[2] * y[3]; 0.04y[1] - 1e4 * y[2] * y[3] - 3e7 * y[2]^2; 3e7 * y[2]^2]
ST_roberdae(t, y) = [-0.04y[1] + 1e4 * y[2] * y[3]; 0.04y[1] - 1e4 * y[2] * y[3] - 3e7 * y[2]^2;
                     y[1] + y[2] + y[3] - 1]
const ST_PROBS = Dict(
    "lv" => (ST_lv, [0, 15], [20.0, 20.0]),
    "vdp1" => (ST_vdp1, [0, 20], [2.0, 0.0]),
    "airy" => (ST_airy, [0, -10], [0.355028053887817239, -0.258819403792806798]),
    "expo" => (ST_expo, [0, 10], [1.0]))
const ST_TIGHT = odeset("RelTol", 1e-8, "AbsTol", 1e-10)
const ST_REF = [
    ("ode15s", "lv", 1, [94, 15, 214], [20.198028701833003, 20.146271209967647]),
    ("ode15s", "lv", 2, [612, 21, 848], [19.684225717576819, 20.241812684866098]),
    ("ode15s", "vdp1", 1, [208, 36, 448], [2.0081722277892542, -0.038242808535879337]),
    ("ode15s", "vdp1", 2, [1327, 65, 1772], [2.0081497478436146, -0.042508263536431737]),
    ("ode15s", "airy", 1, [85, 8, 158], [0.03734262789457763, 1.012456517397065]),
    ("ode15s", "airy", 2, [511, 28, 764], [0.040241019619315158, 0.99626443214277216]),
    ("ode15s", "expo", 1, [42, 1, 89], [4.540217775361195e-05]),
    ("ode15s", "expo", 2, [186, 2, 379], [4.5400167545610766e-05]),
    ("ode23t", "lv", 1, [132, 2, 271], [20.208813363019456, 20.089704192282515]),
    ("ode23t", "lv", 2, [6275, 0, 6348], [19.684332576033363, 20.241726727747146]),
    ("ode23t", "vdp1", 1, [297, 13, 570], [2.0071431737519028, -0.045136290384666204]),
    ("ode23t", "vdp1", 2, [13743, 2, 13992], [2.0081494877645443, -0.042513424269974967]),
    ("ode23t", "airy", 1, [192, 8, 372], [0.048149595174833838, 0.98675332880058175]),
    ("ode23t", "airy", 2, [9618, 0, 9775], [0.040244585347853835, 0.99626122034132791]),
    ("ode23t", "expo", 1, [62, 0, 72], [4.4192562514329929e-05]),
    ("ode23t", "expo", 2, [2252, 0, 2270], [4.5397780781315699e-05]),
]
const ST_SOLVERS = Dict("ode15s" => ode15s, "ode23t" => ode23t)

@testset "odesolvers/stiff" begin
    @testset "MATLAB reference: $s $p $q" for (s, p, q, st, yend) in ST_REF
        f, tspan, y0 = ST_PROBS[p]
        sol = ST_SOLVERS[s](f, tspan, y0, q == 1 ? nothing : ST_TIGHT)
        if s == "ode15s"
            # identical step-size and order selection
            @test sol.stats.nsteps == st[1]
            @test sol.stats.nfailed == st[2]
            @test sol.stats.nfevals == st[3]
            @test norm(sol.y[:, end] - yend, Inf) <= 1e-10 * norm(yend, Inf)
        else
            # ode23t: same method, step counts within 8 %
            @test abs(sol.stats.nsteps - st[1]) <= 0.08 * st[1]
            @test norm(sol.y[:, end] - yend, Inf) <= (q == 1 ? 2e-2 : 2e-6) * norm(yend, Inf)
        end
    end

    # vdp mu = 1000 and Robertson (MATLAB: [nsteps nfailed nfevals npds ndecomps nsolves])
    sol = ode15s(ST_vdp1000, [0, 3000], [2.0, 0.0])
    @test [sol.stats.nsteps, sol.stats.nfailed, sol.stats.nfevals, sol.stats.npds,
           sol.stats.ndecomps, sol.stats.nsolves] == [591, 225, 1883, 45, 289, 1747]
    @test sol.y[:, end] ≈ [-1.5022985005267171, 0.001195058633257019] rtol = 1e-6
    sol = ode23t(ST_vdp1000, [0, 3000], [2.0, 0.0])                 # MATLAB: 776 steps
    @test abs(sol.stats.nsteps - 776) <= 0.1 * 776
    @test abs(sol.y[1, end] + 1.5048996585226573) < 2e-2

    optR = odeset("RelTol", 1e-4, "AbsTol", [1e-6, 1e-10, 1e-6])
    yR = [0.0049379578028564859, 1.9848916091891624e-08, 0.99506202234822638]
    sol = ode15s(ST_rober, [0, 4e5], [1.0, 0, 0], optR)
    @test [sol.stats.nsteps, sol.stats.nfailed, sol.stats.nfevals, sol.stats.npds,
           sol.stats.ndecomps, sol.stats.nsolves] == [239, 8, 516, 6, 56, 490]
    @test sol.y[:, end] ≈ yR rtol = 1e-8
    sol = ode23t(ST_rober, [0, 4e5], [1.0, 0, 0], optR)              # MATLAB: 316 steps
    @test abs(sol.stats.nsteps - 316) <= 0.1 * 316
    @test norm((sol.y[:, end] - yR) ./ yR, Inf) < 1e-3

    # Robertson as a DAE with a singular mass matrix and inconsistent y0(3)
    optD = odeset("Mass", [1.0 0 0; 0 1 0; 0 0 0], "MassSingular", "yes",
                  "RelTol", 1e-4, "AbsTol", [1e-6, 1e-10, 1e-6])
    for (solver, nref) in ((ode15s, 244), (ode23t, 318))
        sol = solver(ST_roberdae, [0, 4e5], [1.0, 0, 1e-3], optD)
        @test abs(sol.y[3, 1]) < 1e-8                   # consistent initialization
        @test abs(sol.stats.nsteps - nref) <= 0.1 * nref
        @test norm((sol.y[:, end] - yR) ./ yR, Inf) < 1e-3
        @test maximum(abs.(sum(sol.y, dims = 1) .- 1)) < 1e-6   # constraint holds
    end

    # Method of lines for the heat equation with Dirichlet rows in a singular
    # mass matrix (the structure used by pde15s / pde23t).
    n = 20
    x = collect(range(0, 1, length = n)); dx = x[2] - x[1]
    D2 = (diagm(1 => ones(n - 1)) - 2I + diagm(-1 => ones(n - 1))) / dx^2
    M = Matrix(1.0I, n, n); M[1, 1] = 0; M[n, n] = 0
    heat(t, u) = [u[1]; D2[2:n-1, :] * u; u[n]]
    u0 = sin.(pi * x)
    optH = odeset("Mass", M, "MassSingular", "yes", "MStateDependence", "none")
    sol = ode15s(heat, [0, 0.1], u0, optH)
    @test [sol.stats.nsteps, sol.stats.nfailed, sol.stats.nfevals, sol.stats.npds,
           sol.stats.ndecomps, sol.stats.nsolves] == [13, 0, 38, 1, 4, 17]
    @test abs(sol.y[10, end] - 0.3724064887304615) < 1e-10
    t, u = ode15s(heat, [0, 0.05, 0.1], u0, optH; nargout = 2)
    @test u[:, 10] ≈ [0.99658449300666985, 0.6093194434484922, 0.3724064887304615] rtol = 1e-10
    t, u = ode23t(heat, [0, 0.05, 0.1], u0, optH; nargout = 2)
    @test u[:, 10] ≈ [0.99658449300666985, 0.60906163078382392, 0.37210390737483751] rtol = 1e-3
    # exact semi-discrete solution decays like exp(-lambda t)
    lam = 4 / dx^2 * sin(pi * dx / 2)^2
    @test abs(u[3, 10] - u0[10] * exp(-lam * 0.1)) < 1e-3

    # options: analytic Jacobian, BDF, MaxOrder, dense output
    J(t, y) = [0.0 1.0; -2000 * y[1] * y[2]-1 1000 * (1 - y[1]^2)]
    sol1 = ode15s(ST_vdp1000, [0, 3000], [2.0, 0.0], odeset("Jacobian", J))
    @test sol1.stats.nfevals < 1883 && abs(sol1.y[1, end] + 1.5023) < 1e-2
    sol2 = ode15s(ST_expo, [0, 10], 1.0, odeset("BDF", "on", "RelTol", 1e-6, "AbsTol", 1e-10))
    @test abs(sol2.y[1, end] - exp(-10)) < 1e-6
    sol3 = ode15s(ST_expo, [0, 10], 1.0, odeset("MaxOrder", 2, "RelTol", 1e-6, "AbsTol", 1e-10))
    @test maximum(sol3.idata.kvec) <= 2 && abs(sol3.y[1, end] - exp(-10)) < 1e-6
    for solver in (ode15s, ode23t)
        s = solver(ST_expo, [0, 2], 1.0, ST_TIGHT)
        tt = collect(range(0, 2, length = 41))
        @test maximum(abs.(vec(deval(s, tt)) .- exp.(-tt))) < 1e-6
        yv, ypv = deval(s, tt; nargout = 2)
        @test maximum(abs.(vec(ypv) .+ exp.(-tt))) < 1e-4
    end
end
