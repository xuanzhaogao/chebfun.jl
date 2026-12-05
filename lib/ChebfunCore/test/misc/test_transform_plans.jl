using ChebfunCore, FFTW, LinearAlgebra, Test

@testset "One-thread transform plans and nonblocking cold misses" begin
    if FFTW.fftw_provider != "fftw" || FFTW.version >= v"3.3.9"
        n = 119
        x = sin.(1:n)
        reference = setprecision(BigFloat, 128) do
            Float64[sum(x[j] * cospi((BigFloat(j) - 0.5) * k / n) for j in eachindex(x))
                    for k in 0:n-1]
        end
        original = FFTW.get_num_threads()
        blas = BLAS.get_num_threads()

        dct_key = (Float64, Int32(FFTW.REDFT10), n, 1, 0, 1)
        dct_cache = ChebfunCore._r2r_workspace_cache()
        ChebfunCore._fft_take(dct_cache, dct_key)
        status, task = FFTW.set_num_threads(3) do
            child = Threads.@spawn chebfun_dct(x)
            status = timedwait(() -> istaskdone(child), 5; pollint=0.01)
            @test FFTW.get_num_threads() == 3
            status, child
        end
        @test status === :ok
        @test fetch(task) ≈ reference atol=2e-13
        @test ChebfunCore._fft_take(dct_cache, dct_key) === nothing
        @test FFTW.get_num_threads() == original
        @test BLAS.get_num_threads() == blas

        cache = ChebfunCore._fft_workspace_cache()
        for (kind, len) in ((:r2c, 37), (:r2c, 5), (:fwd, 5), (:fwd, 37), (:fwd, 32))
            ChebfunCore._fft_take(cache, (Float64, kind, len, 1))
        end
        status, task = FFTW.set_num_threads(3) do
            child = Threads.@spawn begin
                large = ChebfunCore.mfft([1e308; zeros(36)])
                constant = ChebfunCore.mfft(ones(5))
                symmetric = ChebfunCore.mfft(ComplexF64[1, 2+3im, 4+im, 4-im, 2-3im])
                impulses = [ChebfunCore.mfft([z; zeros(ComplexF64, n-1)])
                            for z in (complex(1e308, 1e-300), 1.0im), n in (37, 32)]
                nonfinite = ChebfunCore.mfft(hcat([Inf; ones(36)], [NaN; ones(36)]))
                large, constant, symmetric, impulses, nonfinite
            end
            status = timedwait(() -> istaskdone(child), 5; pollint=0.01)
            @test FFTW.get_num_threads() == 3
            status, child
        end
        @test status === :ok
        large, constant, symmetric, impulses, nonfinite = fetch(task)
        @test all(==(Inf), nonfinite[:, 1])
        @test all(isnan, nonfinite[:, 2])
        @test large isa Vector{Float64}
        @test all(isfinite, large)
        @test maximum(abs, large ./ 1e308 .- 1) <= 4eps()
        @test constant isa Vector{Float64}
        @test constant ≈ [5, 0, 0, 0, 0] atol=4eps()
        @test symmetric isa Vector{Float64}
        @test symmetric ≈ real.(FFTW.fft(ComplexF64[1, 2+3im, 4+im, 4-im, 2-3im]))
        @test all(==(complex(1e308, 1e-300)), impulses[1, 1])
        @test all(==(1.0im), impulses[2, 1])
        @test all(==(complex(1e308, 1e-300)), impulses[1, 2])
        @test all(==(1.0im), impulses[2, 2])

        status, tasks = FFTW.set_num_threads(1) do
            expected = chebfun_dct(x)
            children = [Threads.@spawn(chebfun_dct(x)) for _ in 1:4]
            status = timedwait(() -> all(istaskdone, children), 5; pollint=0.01)
            @test expected ≈ reference atol=2e-13
            @test FFTW.get_num_threads() == 1
            status, children
        end
        @test status === :ok
        @test all(y -> isapprox(y, reference; atol=2e-13), fetch.(tasks))
    end
end

@testset "Small transforms reuse FFTW plans at eight threads" begin
    C = ChebfunCore
    if VERSION >= v"1.12" && C._r2r_provider_supported() && C._fft_has_thread_query()
        n = 137
        x = [sin(i*j/7) for i in 1:n, j in 1:2]
        cache = C._r2r_workspace_cache()
        original = FFTW.get_num_threads()
        for (transform, kind) in (
            (chebfun_dct, FFTW.REDFT10),
            (chebfun_dst, FFTW.RODFT00),
            (v -> C.vals2coeffs(ChebTech1, v), FFTW.REDFT10),
        )
            key = (Float64, Int32(kind), n, size(x, 2), 0, 1)
            # Record the plan returned by the first call, then verify that
            # the second call uses its buffer and returns the same result.
            FFTW.set_num_threads(8) do
                C._fft_take(cache, key)
                first_result = transform(x)
                @test FFTW.get_num_threads() == 8
                work = get(cache.idle, key, nothing)
                @test work !== nothing
                if work !== nothing
                    fill!(work.input, Inf)
                    @test transform(x) == first_result
                    @test all(isfinite, work.input)
                end
                @test FFTW.get_num_threads() == 8
                C._fft_take(cache, key)
                result_at_one = FFTW.set_num_threads(() -> transform(x), 1)
                @test result_at_one == first_result
                @test FFTW.get_num_threads() == 8
            end
        end
        @test FFTW.get_num_threads() == original
    end
end

@testset "Native r2r adapters" begin
    @test ChebfunCore._r2r_provider_supported("fftw")
    @test !ChebfunCore._r2r_provider_supported("mkl")
    @test ChebfunCore._r2r_provider_supported() == (FFTW.fftw_provider == "fftw")
    for T in (Float32, Float64, ComplexF32, ComplexF64), n in (2, 19, 32)
        u = T[sin(i*j) for i in 1:n, j in 1:3]
        T <: Complex && (u .+= im .* reverse(u; dims=1))
        for (f, inverse) in ((chebfun_dct, chebfun_idct), (chebfun_dst, chebfun_idst)), k in 1:4
            expected_type = k == 4 ? promote_type(T, Float64) : T
            y = f(u, k)
            v = inverse(y, k)
            @test eltype(y) === expected_type
            @test eltype(v) === expected_type
            @test v ≈ u
        end
    end
    @test chebfun_dst(im .* [1., 2., 3.]) ≈ [2 + 2sqrt(2), -2, 2sqrt(2) - 2]
    @test isreal(chebfun_idst(im .* [1., 2., 3.]))
    @test isempty(chebfun_dct(Float64[]))
    @test chebfun_dct([4.0], 1) == [2.0]
    @test chebfun_idct(ComplexF64[4], 1) isa Vector{Float64}
    @test chebfun_idct(ComplexF64[4], 1) == [Inf]
    y = chebfun_idct(permutedims(ComplexF64[4, 2im, 0, 4+2im, -2im]), 1)
    @test isequal(y, permutedims([complex(Inf, 0), complex(0, Inf), complex(NaN, 0),
                                complex(Inf, Inf), complex(0, -Inf)]))
    for u in (Float32[1, 2, 3], ComplexF32[1-4im, 2+5im, 3+6im], Float32[4])
        n = length(u)
        for (f, inverse, phase) in ((chebfun_dct, chebfun_idct, cospi),
                                    (chebfun_dst, chebfun_idst, sinpi))
            expected = setprecision(BigFloat, 128) do
                [sum(u[j] * phase((BigFloat(j)-0.5)*(BigFloat(k)-0.5)/n)
                     for j in 1:n) for k in 1:n]
            end
            for (transform, scale) in ((f, 1), (inverse, 2 / n))
                y = transform(u, 4)
                @test eltype(y) === (eltype(u) <: Real ? Float64 : ComplexF64)
                @test y ≈ scale .* expected rtol=4eps()
            end
        end
    end
end

@testset "Single-precision transform result types" begin
    # MATLAB R2025a uses double for the zero-array assignments in DCT-IV,
    # DCT-VII and DST-VI. Concatenation with zeros keeps single precision.
    transforms = ((chebfun_dct, 8, (4, 7)), (chebfun_idct, 8, (4, 6)),
                  (chebfun_dst, 8, (4, 6)), (chebfun_idst, 7, (4, 7)))
    for u in (Float32[1, 2, 3], ComplexF32[1-4im, 2+5im, 3+6im],
              Float32[4], ComplexF32[4+2im], zeros(Float32, 3, 0))
        T = eltype(u)
        for (f, last, double_kinds) in transforms, k in 1:last
            y = f(u, k)
            @test eltype(y) === (k in double_kinds ? promote_type(T, Float64) : T)
            # The singleton IDCT-I is singular, with signed infinities.
            expected = f(promote_type(T, Float64).(u), k)
            if f === chebfun_idct && k == 1 && size(u, 1) == 1
                @test y == expected
            else
                @test y ≈ expected rtol=8eps(Float32)
            end
        end
    end
    for (f, _, _) in transforms, k in 1:4
        y = f(Float32[], k)
        @test isempty(y)
        @test eltype(y) === (k == 4 ? Float64 : Float32)
    end
    for f in (chebfun_dst, chebfun_idst)
        y = f(ComplexF32[1im, 2im, 3im], 1)
        @test eltype(y) === Float32
        @test y ≈ f(ComplexF64[1im, 2im, 3im], 1) rtol=8eps(Float32)
    end

    if ChebfunCore._fft_has_thread_query()
        cache = ChebfunCore._r2r_workspace_cache()
        for T in (Float32, ComplexF32)
            u = T[1, 2, 3]
            T <: Complex && (u .+= im .* reverse(u))
            for kind in (ChebfunCore._CHEBFUN_DCT_KINDS..., ChebfunCore._CHEBFUN_DST_KINDS...)
                ChebfunCore._fft_take(cache, (T, Int32(kind), length(u), 1, 0, 1))
            end
            task = FFTW.set_num_threads(3) do
                child = Threads.@spawn [f(u, k) for (f, last, _) in transforms for k in 1:last]
                @test timedwait(() -> istaskdone(child), 5; pollint=0.01) === :ok
                child
            end
            cold = fetch(task)
            warm = FFTW.set_num_threads(1) do
                [f(u, k) for (f, last, _) in transforms for k in 1:last]
                [f(u, k) for (f, last, _) in transforms for k in 1:last]
            end
            for (y, expected) in zip(cold, warm)
                @test eltype(y) === eltype(expected)
                @test y ≈ expected rtol=8eps(Float32)
            end
        end
    end
end

@testset "Basis workspace precision and normalization" begin
    for T in (Float32, Float64, BigFloat)
        x = T[1, -2, 3, -1, 4, 2, 3, 1]
        basis = Matrix{T}(I, length(x), length(x))
        A = leg2cheb(basis)
        scaled = x .* sqrt.(T.(0:length(x)-1) .+ T(0.5))
        @test cheb2leg(leg2cheb(x, "normalize"), "norm") ≈ x
        @test leg2cheb(x, "transpose", "norm") ≈ transpose(A) * scaled
        @test leg2cheb(complex.(x, reverse(x))) ≈ complex.(A*x, A*reverse(x))
        @test eltype(cheb2leg(x)) === T
    end
    @test cheb2leg([3.0], "norm") == [3.0]
    @test leg2cheb([3.0], "norm", "transpose") == [3sqrt(0.5)]

    low = setprecision(BigFloat, 16) do
        BigFloat[0, 0, 1]
    end
    setprecision(BigFloat, 256) do
        expected = BigFloat[-1, 0, 4] ./ 3
        r = cheb2leg(low)
        z = cheb2leg(complex.(low, low))
        @test all(x -> precision(x) == 256, r)
        @test all(x -> precision(real(x)) == precision(imag(x)) == 256, z)
        @test r ≈ expected rtol=8eps(BigFloat)
        @test z ≈ complex.(expected, expected) rtol=8eps(BigFloat)
        @test low == [0, 0, 1] && all(x -> precision(x) == 16, low)
    end
end

@testset "Legacy basis inputs" begin
    c = [1.0, 2.0, 3.0]
    @test cheb2jac(Any[c...], 0.25, 0.75) ≈ cheb2jac(c, 0.25, 0.75)
    @test cheb2leg(Real[c...]) ≈ cheb2leg(c)
    @test eltype(cheb2leg(Float16.(c))) === Float64
    @test eltype(leg2cheb(Float16.(c))) === Float64

    for convert_basis in (cheb2leg, leg2cheb, c -> cheb2jac(c, 0.25, 0.75))
        @test all(isnan, convert_basis([0.0, NaN, 1.0]))
    end
    @test isequal(cheb2leg([0.0, Inf, 1.0]), [NaN, Inf, NaN])
    @test isequal(leg2cheb([0.0, Inf, 1.0]), [NaN, Inf, NaN])
    @test all(isnan, cheb2jac([0.0, Inf, 1.0], 0.25, 0.75))
end

@testset "Large Chebyshev to Jacobi pointwise accuracy" begin
    c = [cos(k/91)*sin(1/7)/sqrt(k) for k in 1:4096]
    j = cheb2jac(c, 0.25, 0.75)
    setprecision(BigFloat, 256) do
        a, b = BigFloat(0.25), BigFloat(0.75)
        for x in BigFloat[-1, -0.999, -0.9, 0, 0.3, 0.999, 1]
            p0, p1 = one(x), ((a-b) + (a+b+2)*x) / 2
            t0, t1 = one(x), x
            actual = j[1]*p0 + j[2]*p1
            expected = c[1]*t0 + c[2]*t1
            for k in 2:length(c)-1
                z = 2k + a + b
                p = ((z-1)*((z-2)*z*x + a^2-b^2)*p1 -
                     2(k+a-1)*(k+b-1)*z*p0) / (2k*(k+a+b)*(z-2))
                t = 2x*t1 - t0
                actual += j[k+1]*p
                expected += c[k+1]*t
                p0, p1 = p1, p
                t0, t1 = t1, t
            end
            @test abs(actual-expected) <= 4e-13 * max(1, abs(expected))
        end
    end
end

@testset "Padua order and mask" begin
    for n in (1, 2, 7, 150, 151)
        dom = [-2.0, 3.0, -4.0, 5.0]
        port, portmask = invoke(paduapts, Tuple{Integer,Any}, n, dom; nargout=2)
        points, mask = paduapts(n, dom; nargout=2)
        @test maximum(abs, points-port) <= 2e-15
        @test mask == portmask
    end
end

@testset "Batched type III NUFFT" begin
    n = 1024
    k = 0:n-1
    c = exp.(-k ./ 128) .* cis.(k ./ 5)
    x = (k .+ 0.1 .* sin.(k)) ./ n
    omega = k .+ 0.2 .* sin.(k)
    y, plan = chebfun_nufft(c, x, omega, 3; nargout=2)
    @test plan === nothing
    if !ChebfunCore._fft_matlab_batching()
        @test ChebfunCore._nufft_native_type3(c, x, omega, eps()) == y
    end
    # Keep the same qualified jitter, with one frequency just below zero.
    omega_negative = copy(omega)
    omega_negative[1] = -0.125
    @test ChebfunCore._nufft_native_type3(c, x, omega_negative, eps()) === nothing
    setprecision(BigFloat, 128) do
        for i in (1, 2, 7, 17, n÷5, n÷2, n)
            expected = sum(Complex{BigFloat}(c[j]) * cispi(-2BigFloat(x[i])*omega[j])
                           for j in 1:n)
            @test abs(y[i] - expected) <= 1e-12 * max(1, abs(expected))
        end
    end

    n = 2048
    k = 0:n-1
    c = [zeros(n-1); 1]
    x = (k .+ 0.5) ./ n
    omega = k .+ 0.5
    @test ChebfunCore._nufft_native_type3(c, x, -omega, eps()) === nothing
    @test ChebfunCore._nufft_native_type3(c, x, k .+ 0.125, eps()) === nothing
    @test chebfun_nufft(c, x, -omega, 3) == chebfun_nufft(c, x, reshape(-omega, :, 1), 3)
end

@testset "Prepared r2r chunks under a caller FFTW scope" begin
    if VERSION >= v"1.12" && Threads.nthreads() > 1 &&
       ChebfunCore._r2r_provider_supported() && !ChebfunCore._fft_matlab_batching()
        C = ChebfunCore
        x = [sin(i*j/7) for i in 1:16384, j in 1:8]
        serial = C._r2r_transform(x, FFTW.REDFT10, 0.5; threading=false)
        expected = chebfun_dct(x)
        @test expected ≈ serial
        status, task = FFTW.set_num_threads(3) do
            child = Threads.@spawn chebfun_dct(x)
            status = timedwait(() -> istaskdone(child), 5; pollint=0.01)
            @test FFTW.get_num_threads() == 3
            status, child
        end
        @test status === :ok
        @test fetch(task) == expected
    end
end

@testset "Cold planning restores the caller's FFTW count" begin
    if Threads.nthreads() > 1 && (FFTW.fftw_provider != "fftw" || FFTW.version >= v"3.3.9")
        for (count, n) in ((1, 1031), (3, 1049))
            FFTW.set_num_threads(count) do
                active = Threads.Atomic{Bool}(true)
                ready = Threads.Atomic{Bool}(false)
                observer = Threads.@spawn begin
                    counts = Set{Int}()
                    blas_counts = Set{Int}()
                    while active[]
                        push!(counts, FFTW.get_num_threads())
                        push!(blas_counts, BLAS.get_num_threads())
                        ready[] = true
                        yield()
                    end
                    counts, blas_counts
                end
                while !ready[]
                    yield()
                end
                expected_blas = BLAS.get_num_threads()
                try
                    x = sin.(1:n)
                    @test FFTW.get_num_threads() == count
                    @test chebfun_idct(chebfun_dct(x)) ≈ x
                    @test FFTW.get_num_threads() == count
                finally
                    active[] = false
                end
                observed, observed_blas = fetch(observer)
                # FFTW's scoped planner may temporarily select one thread.
                @test count in observed
                @test observed ⊆ Set([1, count])
                @test observed_blas == Set([expected_blas])
            end
        end
    end
end

@testset "Offset axes in transform adapters" begin
    data = reshape(collect(1.0:20.0), 5, 4)
    u = view(data, Base.IdentityUnitRange(2:4), Base.IdentityUnitRange(2:3))
    v = view(data[:, 1], Base.IdentityUnitRange(2:4))
    for x in (u, v)
        for f in (cheb2leg, leg2cheb, x -> cheb2jac(x, 0.25, 0.75),
                  x -> jac2cheb(x, 0.25, 0.75), x -> ultra2ultra(x, 0.5, 1.0),
                  x -> ultra2ultra(x, 0.0, 0.5))
            @test f(x) == f(collect(x))
        end
        for f in (chebfun_dct, chebfun_idct, chebfun_dst, chebfun_idst), kind in 1:4
            @test f(x, kind) == f(collect(x), kind)
        end
        for f in (ChebfunCore.vals2coeffs, ChebfunCore.coeffs2vals)
            @test f(ChebTech1, x) == f(ChebTech1, collect(x))
        end
    end
end

@testset "Offset axes in cold and warm FFTs" begin
    C = ChebfunCore
    if C._fft_has_thread_query()
        for (f, reference, x, kind) in (
            (C.mfft, FFTW.fft, sin.(1:48), :r2c),
            (C.mifft, FFTW.ifft, cis.(1:48), :bwd),
        )
            offset = view(x, Base.IdentityUnitRange(2:48))
            packed = collect(offset)
            C._fft_take(C._fft_workspace_cache(), (Float64, kind, length(offset), 1))
            expected = reference(packed)
            task = FFTW.set_num_threads(3) do
                child = Threads.@spawn f(offset)
                @test timedwait(() -> istaskdone(child), 5; pollint=0.01) === :ok
                child
            end
            @test fetch(task) ≈ expected rtol=16eps()
            FFTW.set_num_threads(1) do
                warm = f(packed)
                @test f(offset) == warm
            end
        end
    end
end

@testset "Offset axes in type III NUFFT" begin
    if ChebfunCore._fft_has_thread_query()
        n = 1024
        k = 0:n-1
        c = exp.(-k ./ 128) .* cis.(k ./ 5)
        x = (k .+ 0.1 .* sin.(k)) ./ n
        omega = k .+ 0.2 .* sin.(k)
        c_offset = view([0; c], Base.IdentityUnitRange(2:n+1))
        x_offset = view([0; 0; x], Base.IdentityUnitRange(3:n+2))
        omega_offset = view([0; 0; 0; omega], Base.IdentityUnitRange(4:n+3))
        for count in (3, 1)
            FFTW.set_num_threads(count) do
                expected = chebfun_nufft(c, x, omega, 3)
                @test chebfun_nufft(c_offset, x_offset, omega_offset, 3) == expected
            end
        end
    end
end

@testset "Jacobi conversion of padded constants" begin
    x = [1.0; zeros(4095)]
    for (a, b) in ((25.0, 25.0), (0.25, 50.0), (50.0, -0.75))
        @test cheb2jac(x, a, b) == x
        @test jac2cheb(x, a, b) == x
    end
end

@testset "Jacobi conversion near minus one" begin
    a, b = nextfloat(-1.0), nextfloat(-1.0, 2)
    linear = cheb2jac([0.0, 1.0], a, b)
    quadratic = cheb2jac([0.0, 0.0, 1.0], a, b)
    setprecision(BigFloat, 256) do
        alpha, beta = BigFloat(a), BigFloat(b)
        for x in BigFloat[-1, -0.5, 0, 0.25, 1]
            u, v = (x-1)/2, (x+1)/2
            p1 = (beta+1)*u + (alpha+1)*v
            p2 = (beta+1)*(beta+2)/2*u^2 + (alpha+2)*(beta+2)*u*v +
                 (alpha+1)*(alpha+2)/2*v^2
            @test abs(linear[1] + linear[2]*p1 - x) <= 4eps()
            @test abs(quadratic[1] + quadratic[2]*p1 + quadratic[3]*p2 -
                      (2x^2-1)) <= 4eps()
        end
    end
end

@testset "Jacobi conversion outside the fast plan range" begin
    # P₁^(50,25)(x) = (25 + 77x)/2.
    x = zeros(ComplexF64, 4096, 2)
    x[1, :] .= (1, -im)
    x[2, :] .= (2im, 3)
    j = copy(x)
    j[1, :] .-= (25 / 77) .* x[2, :]
    j[2, :] .*= 2 / 77
    @test cheb2jac(x, 50.0, 25.0) ≈ j rtol=4eps()
    @test jac2cheb(j, 50.0, 25.0) ≈ x rtol=4eps()
    @test all(iszero, view(cheb2jac(x, 50.0, 25.0), 3:4096, :))

    c = [zeros(Float32, 127); 1f0]
    wide = jac2cheb(c, 50f0, 25f0)
    @test wide isa Vector{Float64}
    @test all(isfinite, wide)
    @test sum(BigFloat, wide) ≈ binomial(big(177), 127) rtol=2e-13
    @test eltype(jac2cheb(Float32[0, 1], 50f0, 25f0)) === Float32
end
