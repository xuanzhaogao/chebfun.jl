using ChebfunCore, Test
using SpecialFunctions: beta, loggamma

# Jacobi polynomial recurrence at 256-bit precision, with a derivative
# computed from the last two polynomials. The Float64 node only seeds Newton.
function gaussian_reference(n, alpha, beta_parameter, guesses)
    return setprecision(BigFloat, 256) do
        a, b = BigFloat(alpha), BigFloat(beta_parameter)
        ab = a + b
        recurrence = map(1:n-1) do k
            A = 2 * (k + 1) * (k + ab + 1) * (2k + ab)
            B = (2k + ab + 1) * (a^2 - b^2)
            C = (2k + ab) * (2k + ab + 1) * (2k + ab + 2)
            D = 2 * (k + a) * (k + b) * (2k + ab + 2)
            return B / A, C / A, D / A
        end
        scale = big(2)^(ab + 1) * exp(loggamma(n + a + 1) + loggamma(n + b + 1) -
                                     loggamma(n + ab + 1) - loggamma(BigFloat(n + 1)))
        map(guesses) do guess
            x = BigFloat(guess)
            for _ in 1:8
                prev, p = one(x), (a - b + (ab + 2) * x) / 2
                for (B, C, D) in recurrence
                    prev, p = p, (B + C * x) * p - D * prev
                end
                d = (n * (a - b - (2n + ab) * x) * p + 2 * (n + a) * (n + b) * prev) /
                    ((2n + ab) * (1 - x^2))
                step = p / d
                abs(step) <= big"1e-65" && return x, scale / ((1 - x^2) * d^2)
                x -= step
            end
            error("BigFloat Jacobi root did not converge")
        end
    end
end

# Independent closed-form Gaussian Chebyshev reference in ascending order.
function weighted_chebyshev_reference(n, a, b, indices)
    return setprecision(BigFloat, 256) do
        p = BigFloat(pi)
        map(indices) do i
            k = BigFloat(n + 1 - i)
            if a == b == -0.5
                t = (2k - 1) * p / (2n)
                return cos(t), p / n
            elseif a == b == 0.5
                t = k * p / (n + 1)
                return cos(t), p / (n + 1) * sin(t)^2
            elseif a == -0.5
                t = (2k - 1) * p / (2n + 1)
                return cos(t), 4p / (2n + 1) * cos(t / 2)^2
            else
                t = 2k * p / (2n + 1)
                return cos(t), 4p / (2n + 1) * sin(t / 2)^2
            end
        end
    end
end

function quadrature_indices(n)
    n <= 128 && return 1:n
    return sort!(unique!([1:4; round.(Int, (n + 1) .* [1/16, 1/4, 1/2, 3/4, 15/16]); n-3:n]))
end

function check_gaussian_rule(x, w, a, b, indices, reference, tol)
    @test issorted(x) && allunique(x) && all(isfinite, x) && all(>(0), w)
    @test all(zip(indices, reference)) do (i, (xref, wref))
        abs(x[i] - xref) <= tol * max(1, abs(xref)) &&
        abs(w[i] - wref) <= min(tol, max(big"1e-10" * abs(wref), nextfloat(0.0)))
    end
    mass = 2.0^(a + b + 1) * beta(a + 1, b + 1)
    mean = (b - a) / (a + b + 2)
    second = (1 + (b - a)^2 / (a + b + 2)) / (a + b + 3)
    if a == b == -0.5
        # Each π/n weight incurs two roundings, so their exact sum has relative error at most γ₂.
        p = BigFloat(pi)
        @test abs(sum(BigFloat, w) - p) <= (eps() / (1 - eps())) * p
    else
        @test abs(sum(w) - mass) <= tol * max(1, mass)
    end
    @test abs(sum(w .* x) - mass * mean) <= tol * max(1, mass)
    if length(x) > 1
        @test abs(sum(w .* x.^2) - mass * second) <= tol * max(1, mass)
    end
end

@testset "Jacobi endpoint fallback pointwise accuracy" begin
    a = nextfloat(-1.0)
    for (b, guesses) in ((40.0, [0.907, 0.999]), (15.0, [0.536, 0.864, 0.999]))
        n = length(guesses)
        reference = gaussian_reference(n, a, b, guesses)
        mass = 2^(a + b + 1) * beta(a + 1, b + 1)
        vref = [sqrt(w * (1 - x) * (1 + x)) for (x, w) in reference]
        vref ./= maximum(vref)
        vref[2:2:end] .*= -1
        for T in (Float64, BigFloat)
            grid = JacobiGrid(T(a), T(b))
            x, w = @inferred quadrature(grid, n)
            @test -1 < first(x) && last(x) < 1 && all(>(0), diff(x))
            @test all(isfinite, w) && all(>(0), w)
            @test all(abs(x[i] - reference[i][1]) <= eps(Float64) for i in eachindex(x))
            @test all(abs(w[i] / reference[i][2] - 1) <= 1e-12 for i in eachindex(w))
            @test abs(sum(w) / mass - 1) <= 1e-12
            v = @inferred barycentric_weights(grid, n)
            @test all(abs(v[i] / vref[i] - 1) <= 1e-12 for i in eachindex(v))
        end
    end
end

@testset "Qualified quadrature backends" begin
    for n in (21, 42, 59, 60, 61, 170, 171, 255, 256, 1500, 1501, 3950, 3951)
        i = quadrature_indices(n)
        x, w = @inferred quadrature(LegendreGrid(), n)
        @test ChebfunCore._legpts_backend_qualified(n)
        check_gaussian_rule(x, w, 0.0, 0.0, i, gaussian_reference(n, 0.0, 0.0, x[i]), 1e-14)
    end
    for n in (3, 4, 5, 20)
        @test !ChebfunCore._legpts_backend_qualified(n)
        @test legpts(n; nargout=3) == legpts(n, "REC"; nargout=3)
    end
    @test ChebfunCore._legpts_backend_qualified(850_000)
    @test !ChebfunCore._legpts_backend_qualified(850_001)

    @testset "Legendre upper cutoff" begin
        n = 850_000
        x, w = quadrature(LegendreGrid(), n)
        xa, wa, v = legpts(n; nargout=3)
        t = angles(LegendreGrid(), n)
        # Rounded samples from a 192-bit Newton/Legendre recurrence,
        # normalized at the two central nodes before rounding.
        for (j, node, weight, bary, angle) in (
            (1, -0.9999999999959978, 1.027093791156874e-11, 4.716329119186724e-9, 2.8292048742272908e-6),
            (2, -0.9999999999789126, 2.3908788391344993e-11, 1.6517316105358292e-8, 6.49420572139192e-6),
            (3, -0.9999999999481751, 3.756683280638662e-11, 3.245794352117984e-8, 1.0180850379394498e-5),
            (4, -0.9999999999037784, 5.1226631200930295e-11, 5.164564373464590e-8, 1.3872385297436416e-5),
            (53125, -0.980785483198327, 7.210479517423124e-7, 0.08616882758868126, 0.19634850135327414),
            (212500, -0.7071077612328764, 2.613455392282475e-6, 0.5946023213253798, 0.7853967774016777),
        ), (k, node, angle) in ((j, node, pi-angle), (n+1-j, -node, angle))
            @test abs(x[k] - node) <= 1e-14 && abs(xa[k] - node) <= 1e-14
            tol = min(1e-14, 1e-10 * weight)
            @test abs(w[k] - weight) <= tol && abs(wa[k] - weight) <= tol
            @test abs(v[k] - (isodd(k) ? bary : -bary)) <= min(1e-14, 1e-10 * bary)
            @test abs(t[k] - angle) <= 1e-14
        end
        @test abs(sum(w) - 2) <= 2e-14
        @test abs(sum(w .* x)) <= 2e-14
        @test abs(sum(w .* x.^2) - 2 / 3) <= 2e-14
    end

    for (a, b) in ((-0.75, -0.7), (-0.75, 1.5), (0.25, 0.75), (1.5, -0.75), (1.49, 1.5)),
        n in (3, 19, 20, 42, 99, 100)
        i = quadrature_indices(n)
        x, w = @inferred quadrature(JacobiGrid(a, b), n)
        @test ChebfunCore._jacpts_backend_qualified(n, a, b)
        check_gaussian_rule(x, w, a, b, i, gaussian_reference(n, a, b, x[i]), 1e-12)
    end
    a, b = -0.99, -0.98
    @test !ChebfunCore._jacpts_backend_qualified(42, a, b)
    @test jacpts(42, a, b; nargout=3) == jacpts(42, a, b, "REC"; nargout=3)

    for (a, b) in ((-0.5, -0.5), (0.5, 0.5), (-0.5, 0.5), (0.5, -0.5)),
        n in (3, 42, 65_535, 65_536, 65_537)
        i = quadrature_indices(n)
        x, w = @inferred quadrature(JacobiGrid(a, b), n)
        reference = weighted_chebyshev_reference(n, a, b, i)
        check_gaussian_rule(x, w, a, b, i, reference, 1e-14)
        v = barycentric_weights(JacobiGrid(a, b), n)
        # The continuous maximum is at x = 0 for T/U and x = ±1/3 for
        # V/W. Compare the nearest nodes to normalize the discrete rule.
        peak = a == b ? (n + 1) / 2 :
               n + 1 - ((2n + 1) * acos(a < 0 ? 1/3 : -1/3) / pi + (a < 0)) / 2
        peaks = clamp(floor(Int, peak), 1, n):clamp(ceil(Int, peak), 1, n)
        scale = maximum(sqrt((1 - node^2) * weight)
                        for (node, weight) in weighted_chebyshev_reference(n, a, b, peaks))
        @test all(zip(i, reference)) do (j, (node, weight))
            magnitude = sqrt((1 - node^2) * weight) / scale
            abs(v[j] - (isodd(j) ? magnitude : -magnitude)) <= min(1e-14, 1e-10 * magnitude)
        end
        xm, wm = quadrature(JacobiGrid(a, b, (-2.0, 4.0)), n)
        @test xm == 1 .+ 3 .* x
        @test wm == 3^(a + b + 1) .* w
    end

    # Compare complete mapped and auxiliary output vectors at small sizes.
    for (grid, a, b, tol) in ((LegendreGrid((-2.0, 4.0)), 0.0, 0.0, 1e-14),
                              (JacobiGrid(0.25, 0.75, (-2.0, 4.0)), 0.25, 0.75, 1e-12))
        x, w = quadrature(grid, 42)
        v = barycentric_weights(grid, 42)
        refs = gaussian_reference(42, a, b, (x .- 1) ./ 3)
        vr = [sqrt(weight * (1 - node) * (1 + node)) for (node, weight) in refs]
        vr ./= maximum(vr)
        @test all(eachindex(x)) do i
            node, weight = refs[i]
            abs(x[i] - (1 + 3node)) <= 3tol &&
            abs(w[i] - 3^(a + b + 1) * weight) <= 3^(a + b + 1) * tol &&
            abs(v[i] - (isodd(i) ? vr[i] : -vr[i])) <= tol
        end
        if grid isa LegendreGrid
            @test all(abs.(angles(grid, 42) .- [acos(node) for (node, _) in refs]) .<= tol)
        end
    end

    # Check the weighted Radau/Lobatto interiors and endpoints independently.
    a, b, n = 0.25, 0.4, 42
    x, w, v = radaupts(n, a, b; nargout=3)
    r = gaussian_reference(n-1, a, b+1, x[2:end])
    @test x[1] == -1
    @test all(abs(x[i+1] - node) < 1e-12 && abs(w[i+1] - weight / (1 + node)) < 1e-12
              for (i, (node, weight)) in enumerate(r))
    @test abs(sum(w) - 2^(a+b+1) * beta(a+1, b+1)) < 1e-12
    @test abs(sum(v)) < 1e-12

    x, w, v = lobpts(n, a, b; nargout=3)
    r = gaussian_reference(n-2, a+1, b+1, x[2:end-1])
    @test x[1] == -1 && x[end] == 1
    @test all(abs(x[i+1] - node) < 1e-12 && abs(w[i+1] - weight / (1 - node^2)) < 1e-12
              for (i, (node, weight)) in enumerate(r))
    @test abs(sum(w) - 2^(a+b+1) * beta(a+1, b+1)) < 1e-12
    @test abs(sum(v)) < 1e-12 && abs(sum(v .* x)) < 1e-12
end
