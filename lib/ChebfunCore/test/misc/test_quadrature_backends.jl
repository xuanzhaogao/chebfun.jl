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
    @test abs(sum(w) - mass) <= tol * max(1, mass)
    @test abs(sum(w .* x) - mass * mean) <= tol * max(1, mass)
    if length(x) > 1
        @test abs(sum(w .* x.^2) - mass * second) <= tol * max(1, mass)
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
        check_gaussian_rule(x, w, a, b, i, weighted_chebyshev_reference(n, a, b, i), 1e-14)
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
