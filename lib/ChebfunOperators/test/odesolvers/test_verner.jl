using ChebfunCore, Chebfun1D, ChebfunOperators, LinearAlgebra, Test

# Generate each multiset of children once, in nondecreasing tree-index order.
function verner_child_sets(sizes, remaining, first = 1)
    remaining == 0 && return [Int[]]
    sets = Vector{Int}[]
    for j in first:length(sizes)
        size = sizes[j]
        size > remaining && break
        for tail in verner_child_sets(sizes, remaining - size, j)
            push!(sets, [j; tail])
        end
    end
    return sets
end

# Butcher's order conditions, one per unordered rooted tree. A leaf has
# elementary stage weight 1. At a parent, multiply A times each child weight.
function verner_conditions(A, b, bh, BI)
    p = size(BI, 2)
    sizes = Int[1]
    densities = Int[1]
    stages = [ones(BigFloat, size(A, 1))]
    integrated = [A * stages[1]]
    for order in 2:p+1
        for children in verner_child_sets(sizes, order - 1)
            stage = ones(BigFloat, size(A, 1))
            for j in children
                stage .*= integrated[j]
            end
            push!(stages, stage)
            push!(integrated, A * stage)
            push!(densities, order * prod(densities[children]))
            push!(sizes, order)
        end
    end
    b_max = bh_max = bi_max = big"0.0"
    for (order, density, stage) in zip(sizes, densities, stages)
        exact = inv(BigFloat(density))
        base = view(stage, 1:length(b))
        b_max = max(b_max, abs(dot(b, base) - exact))
        if order <= p
            bh_max = max(bh_max, abs(dot(bh, base) - exact))
            for k in 1:p
                bi_max = max(bi_max, abs(dot(view(BI, :, k), stage) -
                                         (k == order ? exact : 0)))
            end
        end
    end
    return (; sizes, b_max, bh_max, bi_max)
end

function verner_dense_error(A, BI, h)
    # y' = y², y(0) = 1, so y(t) = 1/(1-t).
    stages = ones(BigFloat, size(A, 1))
    for j in 2:length(stages)
        y = 1 + h * dot(view(A, j, 1:j-1), view(stages, 1:j-1))
        stages[j] = y^2
    end
    u = big"0.37"
    approx = 1 + h * dot(stages, BI * [u^k for k in axes(BI, 2)])
    return abs(approx - inv(1 - u * h))
end

@testset "odesolvers/Verner" begin
    @testset "ode78 R2025a controller" begin
        vdp = (t, y) -> [y[2], (1 - y[1]^2) * y[2] - y[1]]
        sol = ode78(vdp, [0, 20], [2, 0], odeset("RelTol", 1e-6))
        @test sol.stats.nsteps == 58
        @test sol.stats.nfailed == 18
        @test sol.stats.nfevals == 1202
        # The second step is sensitive to rounding in the nearly cancelled error estimate.
        @test sol.x[1:3] ≈ [0, 0.071131176401556903, 0.3409205639925213] atol = 5e-12 rtol = 0
    end

    @testset "$(m.name) order conditions" for m in (ChebfunOperators._ode78_method, ChebfunOperators._ode89_method)
        A, b, E, c, BI = BigFloat.(m.A), BigFloat.(m.b), BigFloat.(m.E),
                          BigFloat.(m.c), BigFloat.(m.BI)
        @test maximum(abs, c - vec(sum(A, dims = 2))) < 1e-14
        result = verner_conditions(A, b, b - E, BI)
        # Counts by order for unordered rooted trees (including the leaf).
        counts = [1, 1, 2, 4, 9, 20, 48, 115, 286]
        @test [count(==(k), result.sizes) for k in 1:size(BI, 2)+1] ==
              counts[1:size(BI, 2)+1]
        @test result.b_max < 2e-13
        @test result.bh_max < 4e-13
        # The monomial coefficients of the ode78 extension reach 1e5 in magnitude.
        @test result.bi_max < 5e-10
        rate = log2(verner_dense_error(A, BI, big"0.25") /
                    verner_dense_error(A, BI, big"0.125"))
        @test rate >= size(BI, 2) + 1
    end

    for solver in (ode78, ode89)
        @testset "$solver non-finite trial (NormControl=$mode)" for mode in ("off", "on")
            rhs = (t, y) -> -ChebfunCore.mexp(y[1])
            opts = odeset("InitialStep", 1e4, "MaxStep", 1e4, "NormControl", mode)
            sol = solver(rhs, [0, 1e4], 0, opts)
            # R2025a rejects the overflowing trials and reaches the final time.
            @test sol.stats.nsteps == 12
            @test sol.stats.nfailed == 11
            @test sol.stats.nfevals == (solver === ode78 ? 336 : 417)
            @test sol.x[end] == 1e4
            @test all(isfinite, sol.y)
        end

        @testset "$solver norm-controlled nonnegativity" begin
            opts = odeset("NormControl", "on", "NonNegative", 1)
            sol = solver((t, y) -> -1.0, [0, 2], 1, opts)
            # Step and rejection counts from R2025a.
            @test (sol.stats.nsteps, sol.stats.nfailed) == (solver === ode78 ? (24, 17) : (29, 15))
            @test sol.x[end] == 2
            @test all(>=(0), sol.y)
            @test sol.y[end] == 0
        end

        @testset "$solver nonnegative dense derivative" begin
            opts = odeset("NonNegative", 1, "AbsTol", 2, "InitialStep", 1, "MaxStep", 1)
            sol = solver((t, y) -> -1.0, [0, 1], 0.2, opts)
            v, vp = deval(sol, [0, 0.75, 1]; nargout = 2)
            @test vec(v) == [0.2, 0.0, 0.0]
            @test vec(vp) == [-1.0, 0.0, 0.0]

            # With selected components, only the projected component loses its slope.
            sol = solver((t, y) -> [-1.0, -1.0], [0, 1], [0.2, 0.2], opts)
            v, vp = deval(sol, 0.75, [2, 1]; nargout = 2)
            @test v[1] ≈ -0.55 atol = 1e-10 rtol = 0
            @test vp[1] ≈ -1.0 atol = 1e-10 rtol = 0
            @test v[2] == vp[2] == 0
        end

        @testset "$solver rejected step (NormControl=$mode)" for mode in ("off", "on")
            # An oversized first step forces retries from y = 0, so AbsTol
            # determines the scale even when a trial ends far from zero.
            rhs = (t, y) -> -ChebfunCore.mexp(y[1])
            # R2025a accepts h = 4 on ode89, so start at h = 10 for that pair.
            h, nsteps, first_step, endpoint_tol = solver === ode78 ?
                (4, 5, 0.71000950719925149, 1.1e-5) :
                (10, 4, 0.95574763952179653, 6.2e-8)
            opts = odeset("InitialStep", h, "MaxStep", h, "NormControl", mode)
            sol = solver(rhs, [0, 10], 0, opts)
            @test sol.stats.nsteps == nsteps
            @test sol.stats.nfailed == 3
            @test sol.x[2] ≈ first_step atol = 1e-10 rtol = 0
            @test sol.x[end] == 10
            @test abs(sol.y[end] + ChebfunCore.mlog(11.0)) < endpoint_tol
        end

        @testset "$solver automatic initial step" begin
            d = 1e-5
            # The pulse has unit integral and vanishes outside the first interval.
            pulse = (t, y) -> 0 < t < d ? 30 * (t/d)^2 * (1 - t/d)^2 / d : 0.0
            tspan = [0.0, d, 1.0]
            t, y = solver(pulse, tspan, 0; nargout = 2)
            @test t == tspan
            @test vec(y) ≈ [0, 1, 1] atol = 1e-12 rtol = 0

            override = solver(pulse, tspan, 0, odeset("InitialStep", 0.1))
            @test override.x[2] == 0.1
        end

        @testset "$solver minimum step ($label)" for (label, tfinal, opts) in (
            ("adjacent endpoints", nextfloat(1.0), nothing),
            ("sub-spacing MaxStep", nextfloat(1.0, 64), odeset("MaxStep", eps(1.0) / 4)),
        )
            calls = Ref(0)
            rhs = (t, y) -> begin
                calls[] += 1
                calls[] <= 100 || error("Solver failed to advance in time")
                return 1.0
            end
            sol = solver(rhs, [1.0, tfinal], 0.0, opts)
            @test all(diff(vec(sol.x)) .> 0)
            @test sol.x[end] == tfinal
            @test sol.y[end] ≈ tfinal - 1.0 rtol = 1e-14
        end

        @testset "$solver complex scalar mass ($label)" for (label, mass, dependence) in (
            ("constant", 1im, "weak"),
            ("time-dependent", t -> 1im, "none"),
            ("state-dependent", (t, y) -> 1im, "weak"),
        )
            rhs = (t, y) -> y
            opts = odeset("RelTol", 1e-10, "AbsTol", 1e-12)
            matrix_sol = solver(rhs, [0, 1], 1, odeset(opts, "Mass", fill(1im, 1, 1)))
            sol = solver(rhs, [0, 1], 1, odeset(opts, "Mass", mass,
                         "MStateDependence", dependence))
            @test sol.x[end] == 1
            @test sol.y[end] ≈ exp(-im) atol = 1e-10 rtol = 0
            @test sol.y[end] ≈ matrix_sol.y[end] atol = 1e-14 rtol = 0
        end

        @testset "$solver late complex RHS" begin
            rhs = (t, y) -> t <= 0.5 ? 1.0 : 1 + im * (t - 0.5)^3
            exact(t) = t + im * max(t - 0.5, 0)^4 / 4
            opts = odeset("RelTol", 1e-11, "AbsTol", 1e-13)
            sol = solver(rhs, [0, 1], 0, opts)
            @test eltype(sol.y) == eltype(sol.idata.f3d) == ComplexF64
            q = [0.0, 0.25, 0.75, 1.0]
            v, vp = deval(sol, q; nargout = 2)
            @test vec(v) ≈ exact.(q) atol = 2e-9 rtol = 0
            @test vec(vp) ≈ rhs.(q, nothing) atol = 2e-9 rtol = 0

            # A real event and callback output precede promotion in the same solve.
            event = (t, y) -> ([t - 0.25, t - 0.9], [false, false], [1, 1])
            callback_types = DataType[]
            function output(t, y, flag)
                isempty(flag) && push!(callback_types, eltype(y))
                return false
            end
            outopts = odeset(opts, "Events", event, "OutputFcn", output)
            t, y, te, ye, ie = solver(rhs, q, 0, outopts; nargout = 5)
            @test t == q
            @test vec(y) ≈ exact.(q) atol = 2e-9 rtol = 0
            @test te ≈ [0.25, 0.9] atol = 1e-13 rtol = 0
            @test vec(ye) ≈ exact.(te) atol = 2e-9 rtol = 0
            @test ie == [1, 2]
            @test first(callback_types) == Float64
            @test last(callback_types) == ComplexF64
        end

        @testset "$solver complex interpolation stage" begin
            # Trigger promotion only at the first interior extension stage.
            method = solver === ode78 ? ChebfunOperators._ode78_method : ChebfunOperators._ode89_method
            node = method.c[method.s + 2]
            rhs = (t, y) -> t == node ? 1im : 0.0
            opts = odeset("InitialStep", 1, "MaxStep", 1)
            sol = solver(rhs, [0, 1], 0, opts)
            _, y = solver(rhs, [0, 0.37, 1], 0, opts; nargout = 2)
            @test eltype(y) == eltype(sol.y) == ComplexF64
            @test y[2] == deval(sol, 0.37)[1]
            @test imag(y[2]) != 0
        end

        @testset "$solver output and options" begin
            f = (t, y) -> im * y
            y0 = 1 + 2im
            opts = odeset("RelTol", 1e-10, "AbsTol", 1e-11,
                          "InitialStep", 0.01, "MaxStep", 0.15, "NormControl", "on")
            sol = solver(f, [1.0, 0.0], y0, opts)
            @test sol.solver == string(solver)
            @test size(sol.x) == (1, sol.stats.nsteps + 1)
            @test sol.x[2] ≈ 0.99
            @test maximum(abs, diff(vec(sol.x))) <= 0.15 + eps()
            @test deval(sol, sol.x) == sol.y

            tq = [1, 0.73, 0.42, 0.0]
            exact = y0 .* exp.(im .* (tq .- 1))
            v, vp = deval(sol, tq; nargout = 2)
            @test maximum(abs, vec(v) - exact) < 1e-10
            @test maximum(abs, vec(vp) - im .* exact) < 1e-9
            @test v[1, 1] == sol.y[1, 1]

            t, y = solver(f, tq, y0, opts; nargout = 2)
            @test t == tq
            @test vec(y) ≈ vec(v) rtol = 1e-13
            t, y = solver(f, [1.0, 0.0], y0, opts; nargout = 2)
            @test size(y) == (length(t), 1)
            @test length(t) == 8 * sol.stats.nsteps + 1
            @test t[1:8:end] == vec(sol.x)

            # With Refine=1 and no events, only the propagation stages run.
            calls = Ref(0)
            counted = (t, y) -> (calls[] += 1; y)
            t, _ = solver(counted, [0, 1], 1, odeset("Refine", 1); nargout = 2)
            propagation_stages = solver === ode78 ? 13 : 16
            @test calls[] == propagation_stages * (length(t) - 1)
            calls[] = 0
            sol = solver(counted, [0, 1], 1)
            @test calls[] == sol.stats.nfevals ==
                (solver === ode78 ? 17 : 21) * sol.stats.nsteps

            event = (t, y, rate) -> (y[1] - 1.5, true, 1)
            eopts = odeset("Events", event, "RelTol", 1e-9, "AbsTol", [1e-11])
            rhs = (t, y, rate) -> rate * y
            _, _, te, ye, ie = solver(rhs, [0, 1], 1, eopts, 1; nargout = 5)
            @test te ≈ [log(1.5)] atol = 1e-9
            @test ye ≈ reshape([1.5], 1, 1) atol = 1e-12
            @test ie == [1]
            stopped = solver(rhs, [0, 1], 1, eopts, 1)
            @test stopped.x[end] == stopped.xe[end] == te[end]
            q = (stopped.x[end-1] + stopped.x[end]) / 2
            @test deval(stopped, q)[1] ≈ exp(q) atol = 1e-9
            @test deval(stopped, stopped.x[end]) == stopped.y[:, end:end]

            default = solver(rhs, [0, 1], 1, Float64[], 1)
            @test default.y == solver(rhs, [0, 1], 1, nothing, 1).y
        end
    end
end
