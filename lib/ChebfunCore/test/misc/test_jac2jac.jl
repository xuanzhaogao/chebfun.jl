import SpecialFunctions
# Port of tests/misc/test_jac2jac.m
using ChebfunCore, Test, LinearAlgebra, Random

# The MATLAB test file defines its own direct (O(N^2)) conversions, which are
# ported here as local functions.
function t_jac2jac_cheb2jac_direct(c_cheb, a, b)
    #CHEB2LEG_DIRECT   Convert Cheb to Leg coeffs using the 3-term recurrence.
    N, m = size(c_cheb)                 # Number of columns.
    N = N - 1                           # Degree of polynomial.
    # Don't let N be too big:
    if N > 2^11
        error("CHEBFUN:cheb2jac:arraySize: Maximum transform size (2048) is exceeded.")
    end
    if N <= 0
        return c_cheb                   # Trivial case.
    end
    f = ChebfunCore.coeffs2vals(ChebTech2, [c_cheb; zeros(N, m)])  # Values on 2*N+1 Cheb grid.
    # 2*N+1 Chebyshev grid (reversed order) and Clenshaw-Curtis-Jacobi weights:
    w, x = t_jac2jac_ccjQuadwts(2 * N + 1, a, b)

    # Make the Jacobi-Chebyshev Vandemonde matrix:
    apb = a + b
    aa = a * a
    bb = b * b
    P = zeros(2 * N + 1, N + 1)
    P[:, 1] .= 1
    P[:, 2] = 0.5 .* (2 * (a + 1) .+ (apb + 2) .* (x .- 1))
    for k in 2:N
        k2 = 2 * k
        k2apb = k2 + apb
        q1 = k2 * (k + apb) * (k2apb - 2)
        q2 = (k2apb - 1) * (aa - bb)
        q3 = (k2apb - 2) * (k2apb - 1) * k2apb
        q4 = 2 * (k + a - 1) * (k + b - 1) * k2apb
        P[:, k+1] = ((q2 .+ q3 .* x) .* P[:, k] .- q4 .* P[:, k-1]) ./ q1
    end

    # Scaling:
    scale = zeros(N + 1)
    scale[1] = SpecialFunctions.beta(a + 1, b + 1)
    for n in 0:N-1
        scale[n+2] = (2 * n + a + b + 1) * (n + a + 1) * (n + b + 1) /
                     ((n + 1) * (2 * n + a + b + 3) * (n + a + b + 1)) * scale[n+1]
    end
    scale = 2^(a + b + 1) .* scale

    # Jacobi coefficients:
    return (transpose(P) * (f .* w)) .* (1 ./ scale)
end

function t_jac2jac_ccjQuadwts(n, a, b)
    #CCJQUADWTS   Clenshaw-Curtis-Jacobi quadrature weights.
    if a == b && a == 0     # Clenshaw-Curtis
        c = 2 ./ [1; 1 .- collect(2:2:(n-1)) .^ 2]       # Standard Chebyshev moments
        c = [c; c[fld(n, 2):-1:2]]                       # Mirror for DCT via FFT
        w = real(ChebfunCore.ifft(c))                        # Interior weights
        w = [w; zeros(n - length(w))]
        w1 = w[1] / 2
        w[1] = w1
        w[n] = w1                                        # Boundary weights
    elseif a == b           # Gegenbauer
        l = a + 0.5                                      # Gegenbauer parameter
        g0 = SpecialFunctions.gamma(l + 0.5) * sqrt(pi) / SpecialFunctions.gamma(l + 1)
        k = collect(1:fld(n - 1, 2))
        c = g0 .* [1; cumprod((k .- l .- 1) ./ (k .+ l))]   # Chebyshev moments for (1-x)^a(1+x)^b
        c = [c; c[fld(n, 2):-1:2]]                       # Mirror for DCT via FFT
        w = real(ChebfunCore.ifft(c))                        # Interior weights
        w = [w; zeros(n - length(w))]
        w1 = w[1] / 2
        w[1] = w1
        w[n] = w1                                        # Boundary weights
    else                    # Jacobi
        c = [1; (a - b) / (a + b + 2); zeros(n - 2)]     # Initialise moments
        for r in 1:n        # Recurrence relation for 3F2([r, -r, b +1 ; .5, a+b+2] ; 1 ):
            val = -(2 * (b - a) * c[r+1] + (a + b + 2 - r) * c[r]) / (a + b + 2 + r)
            if r + 2 > length(c)
                push!(c, val)
            else
                c[r+2] = val
            end
        end
        c = 2^(a + b + 1) * SpecialFunctions.gamma(a + 1) * SpecialFunctions.gamma(b + 1) / SpecialFunctions.gamma(a + b + 2) .* c
        v = real(ChebfunCore.ifft([c[1:n]; c[n-1:-1:2]]))   # Mirror for DCT via FFT
        w = [v[1]; 2 .* v[2:n-1]; v[n]]                  # Rescale interior weights
    end
    x = ChebfunCore.chebpts(ChebTech2, n)                    # 2nd-kind Chebyshev points.
    return w, x
end

function t_jac2jac_jac2cheb_direct(c_jac, a, b)
    #JAC2CHEB_DIRECT   Convert Leg to Cheb coeffs using the 3-term recurrence.
    N = size(c_jac, 1) - 1                 # Degree of polynomial.
    # Don't let N be too big:
    if N > 2^11
        error("CHEBFUN:jac2cheb:arraySize: Maximum transform size (2048) is exceeded.")
    end
    if N <= 0
        return c_jac                       # Trivial case.
    end
    x = ChebfunCore.chebpts(ChebTech1, N + 1)  # Chebyshev grid (reversed order).
    # Make the Jacobi-Chebyshev Vandemonde matrix:
    apb = a + b
    aa = a * a
    bb = b * b
    P = zeros(N + 1, N + 1)
    P[:, 1] .= 1
    P[:, 2] = 0.5 .* (2 * (a + 1) .+ (apb + 2) .* (x .- 1))
    for k in 2:N
        k2 = 2 * k
        k2apb = k2 + apb
        q1 = k2 * (k + apb) * (k2apb - 2)
        q2 = (k2apb - 1) * (aa - bb)
        q3 = (k2apb - 2) * (k2apb - 1) * k2apb
        q4 = 2 * (k + a - 1) * (k + b - 1) * k2apb
        P[:, k+1] = ((q2 .+ q3 .* x) .* P[:, k] .- q4 .* P[:, k-1]) ./ q1
    end
    v_cheb = P * c_jac                       # Values on Chebyshev grid.
    return ChebfunCore.vals2coeffs(ChebTech1, v_cheb)   # Chebyshev coefficients.
end

@testset "misc/jac2jac" begin
    Random.seed!(0)
    v = randn(10, 2)
    # Run through a load of alpha, beta, gam, and delta:
    alpha = ChebfunCore.linspace(-0.99, 1.1, 5)
    beta = ChebfunCore.linspace(-0.99, 1.1, 5)
    gam = ChebfunCore.linspace(-0.99, 1.1, 5)
    delta = ChebfunCore.linspace(-0.99, 1.1, 5)

    tol = 2e-10
    pass = Bool[]
    ind = zeros(0, 4)
    # Test accuracy against a direct method:
    for a in alpha, b in beta, g in gam, d in delta
        exact = t_jac2jac_cheb2jac_direct(t_jac2jac_jac2cheb_direct(v, a, b), g, d)
        w = jac2jac(v, a, b, g, d)
        ok = opnorm(exact - w, Inf) < tol
        push!(pass, ok)
        ok || (ind = [ind; [a b g d]])
    end
    # Take a look at ind if there is a failure.
    @test all(pass)

    # Try something over N = 513:
    N = 513
    v = randn(N, 2)
    a = 0.46; b = -0.7; g = 0.56; d = 1.54
    exact = t_jac2jac_cheb2jac_direct(t_jac2jac_jac2cheb_direct(v, a, b), g, d)
    w = jac2jac(v, a, b, g, d)
    @test opnorm(exact - w, Inf) < tol

    # Try alpha + beta = -1:
    N = 513
    v = randn(N, 2)
    a = -0.6; b = -0.4; g = -0.65; d = -0.45
    exact = t_jac2jac_cheb2jac_direct(t_jac2jac_jac2cheb_direct(v, a, b), g, d)
    w = jac2jac(v, a, b, g, d)
    @test opnorm(exact - w, Inf) < 2 * tol

    # Try alpha - gamma approx 0:
    N = 513
    v = randn(N, 2)
    a = 0.1; b = -0.4; g = 0.10000001; d = -0.4
    exact = t_jac2jac_cheb2jac_direct(t_jac2jac_jac2cheb_direct(v, a, b), g, d)
    w = jac2jac(v, a, b, g, d)
    @test opnorm(exact - w, Inf) < tol
end
