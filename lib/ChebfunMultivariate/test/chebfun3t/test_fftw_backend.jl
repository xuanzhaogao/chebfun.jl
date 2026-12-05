using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, SHA, Test
using ChebfunCore: ChebTech1, ChebTech2, TrigTech, mfft, mifft, vals2coeffs, coeffs2vals
using ChebfunMultivariate: ChebFun3, ChebFun3t

@testset "MATLAB FFT dimensions and lengths" begin
    # A row vector transforms along its second dimension by default.
    x = [1.0 2.0]
    y = mfft(x, 4)
    @test y == [3.0 1-2im -1.0 1+2im]
    @test mifft(y, nothing, 2, "symmetric") == [1.0 2.0 0.0 0.0]
    @test mfft([1.0 2.0 3.0; 4.0 5.0 6.0], 2, 2) == [3.0 -1.0; 9.0 -1.0]
end

@testset "FFTW cache preserves recently used workspaces under pressure" begin
    C = ChebfunCore
    cache = C._FFTWorkspaceCache{Int,C._FFTWorkspace}()
    work = C._FFTWorkspace(nothing, zeros(2), zeros(2))
    for key in (1, 2)
        C._fft_return(cache, key, work; entries=2)
    end
    @test C._fft_take(cache, 1) === work
    C._fft_return(cache, 1, work; entries=2)
    C._fft_return(cache, 3, work; entries=2)
    @test sort!(collect(keys(cache.idle))) == [1, 3]
    @test cache.bytes == 2 * C._fft_workspace_bytes(work)
end

@testset "FFTW plans are cached by selected thread count" begin
    fftw = ChebfunCore.FFTW
    if VERSION >= v"1.12" && (fftw.fftw_provider != "fftw" || fftw.version >= v"3.3.9")
        small = complex.(sin.(1:128), cos.(1:128))
        large = repeat(small, 1024)
        cache = ChebfunCore._fft_workspace_cache().idle
        original_threads = fftw.get_num_threads()
        for num_threads in (8, 2, 1)
            fftw.set_num_threads(num_threads) do
                @test mfft(small) ≈ fftw.plan_fft(small; num_threads=1) * small
                @test mfft(large) ≈ fftw.fft(large)
                @test fftw.get_num_threads() == num_threads
            end
        end
        @test fftw.get_num_threads() == original_threads
        @test haskey(cache, (Float64, :fwd, length(small), 1))
        @test !haskey(cache, (Float64, :fwd, length(small), 2))
        @test !haskey(cache, (Float64, :fwd, length(small), 8))
        @test all(n -> haskey(cache, (Float64, :fwd, length(large), n)), (1, 2, 8))
    end
end

@testset "Warm FFT while another task holds the planner lock" begin
    fftw = ChebfunCore.FFTW
    if VERSION >= v"1.12" && (fftw.fftw_provider != "fftw" || fftw.version >= v"3.3.9")
        x = sin.(1:(1 << 17))
        original_threads = fftw.get_num_threads()
        expected = fftw.set_num_threads(1) do
            vals2coeffs(TrigTech, x)
        end
        status, child = fftw.set_num_threads(2) do
            started = Channel{Nothing}(1)
            task = Threads.@spawn begin
                put!(started, nothing)
                vals2coeffs(TrigTech, x)
            end
            take!(started)
            timedwait(() -> istaskdone(task), 5; pollint=0.01), task
        end
        # Leave the scope before fetching so a regression reports a failure.
        @test status === :ok
        @test fetch(child) == expected
        @test fftw.get_num_threads() == original_threads
    end
end

@testset "Warm FFT after changing the configured thread count" begin
    fftw = ChebfunCore.FFTW
    if VERSION >= v"1.12" && (fftw.fftw_provider != "fftw" || fftw.version >= v"3.3.9")
        n = 3 << 16
        x = complex.(sin.(1:n), cos.(1:n))
        cache = ChebfunCore._fft_workspace_cache().idle
        original_threads = fftw.get_num_threads()
        try
            fftw.set_num_threads(1)
            expected = mfft(x)
            for num_threads in (1, 2, 3)
                fftw.set_num_threads(num_threads)
                selected_output = cache[(Float64, :fwd, n, 1)].output
                # A serial fallback can return the same values. Inspect the
                # workspace to verify the cached one-thread plan ran.
                sentinel = complex(Inf, Inf)
                selected_output[1] = sentinel
                status, child = lock(fftw.fftwlock) do
                    task = Threads.@spawn mfft(x)
                    timedwait(() -> istaskdone(task), 5; pollint=0.01), task
                end
                @test status === :ok
                @test fetch(child) ≈ expected
                @test selected_output[1] != sentinel
                @test fftw.get_num_threads() == num_threads
            end
        finally
            fftw.set_num_threads(original_threads)
        end
        @test fftw.get_num_threads() == original_threads
    end
end

@testset "MATLAB FFT real output and signed zeros" begin
    for x in (ones(5), zeros(5), complex.(ones(5)))
        y = mfft(x)
        @test eltype(y) === Float64
        @test isequal(imag.(y), zeros(5))
    end

    x = hcat(ones(5), 1.0:5.0, zeros(5), 2.0:6.0)
    y = mfft(x)
    @test eltype(y) === ComplexF64
    @test isequal(imag.(y[:, [1, 3]]), repeat([0.0, 0.0, 0.0, -0.0, -0.0], 1, 2))
end

@testset "MATLAB length-one FFT storage" begin
    x = [complex(4.0, -0.0)]
    row = reshape([x[1], complex(3.0, 0.0), complex(2.0, -0.0), complex(1.0, 0.0)], 1, :)
    for (a, dim) in ((x, 1), (row, 1), (permutedims(row), 2))
        for n in (nothing, 1)
            for y in (mfft(a, n, dim), mifft(a, n, dim), mifft(a, n, dim, "nonsymmetric"))
                @test eltype(y) === ComplexF64
                @test isequal(y, a)
            end
            y = mifft(a, n, dim, "symmetric")
            @test eltype(y) === Float64
            @test isequal(y, real.(a))
        end
    end
    for transform in (mfft, mifft)
        @test eltype(transform([x; 2.0 + 1.0im], 1)) === Float64
    end
end

@testset "MATLAB transform postprocessing signed zeros" begin
    # MATLAB R2025a num2hex output, including the signed zero components.
    q = reinterpret(Float64, 0x3fd279a74590331c)
    values = hcat(1.0:3.0, zeros(3), ones(3))
    expected = complex.([0.5 -0.0 -0.0; 2.0 0.0 1.0; 0.5 -0.0 -0.0],
                        [q 0.0 0.0; 0.0 0.0 0.0; -q 0.0 0.0])
    @test isequal(vals2coeffs(TrigTech, values), expected)

    values = complex.(0.0, [-1.0, 0.0, 0.0])
    expected = reshape(complex.(0.0, [1 / 3, -1 / 3, 1 / 3]), :, 1)
    @test isequal(vals2coeffs(TrigTech, values), expected)

    values = complex.(0.0, [2.0 1.0 -1.0; -3.0 0.0 2.0; -11.0 -1.0 -1.0])
    expected = complex.([-0.0 0.0 0.0; 0.0 0.0 0.0; -0.0 0.0 -0.0],
                        [-3.75 0.0 0.5; -6.5 -1.0 0.0; -0.75 0.0 -1.5])
    @test isequal(vals2coeffs(ChebTech2, values), expected)
end

function _fft_parity_samples(n, k)
    x = [mod(i*j + i^2*j^2, 101)/19 + mod(i + 2*j, 17)/11 for i in 1:n, j in 1:k]
    z = [complex(x[i, j], mod(i*(i + 19*j), 127)/31 - 1) for i in 1:n, j in 1:k]
    return x, z
end

# References were generated with MATLAB R2025a -singleCompThread, using
# fft(x,[],1), fft(z,[],1), ifft(z,[],1), ifft(fft(x,[],1),[],1), and
# ifft(z,[],1,'symmetric'), or the corresponding Chebfun class methods.
# For each output, hash the little-endian doubles in column-major order,
# all real parts first and then all imaginary parts (including signed zeros).
function _fft_parity_update!(hash, output)
    for part in (real, imag)
        words = htol.(reinterpret(UInt64, part.(vec(output))))
        update!(hash, reinterpret(UInt8, words))
    end
end

function _fft_parity_check(transforms, reference, inputs)
    hashes = [SHA2_256_CTX() for _ in transforms]
    for input in inputs
        for (hash, (_, transform)) in zip(hashes, transforms)
            _fft_parity_update!(hash, transform(input...))
        end
    end
    for (hash, (name, _), expected) in zip(hashes, transforms, reference)
        @testset "$name" begin
            @test bytes2hex(digest!(hash)) == expected
        end
    end
end

@testset "MATLAB R2025a FFTW parity" begin
    # Select the threaded FFTW 3.3.8 library with FFTW_jll's startup preference.
    matlab_fftw = ChebfunMultivariate.FFTW.fftw_provider == "fftw" && ChebfunMultivariate.FFTW.version == v"3.3.8"
    if !matlab_fftw
        @test_skip matlab_fftw
    else
        transforms = (
            "real fft" => (x, z) -> mfft(x, nothing, 1),
            "complex fft" => (x, z) -> mfft(z, nothing, 1),
            "complex ifft" => (x, z) -> mifft(z, nothing, 1),
            "automatic symmetric ifft" => (x, z) -> mifft(mfft(x, nothing, 1), nothing, 1),
            "explicit symmetric ifft" => (x, z) -> mifft(z, nothing, 1, "symmetric"),
        )
        @testset "vectors" begin
            reference = (
                "ddd16e508568d7fad683bf14911a98bad5612f7ba15e2ccfbe884e758387cd85",
                "9021ce1d3f67964db91b7320020d580cb0d9d5d8600df0837953086ea910278a",
                "606e050b3acd2b1d1c6efa4a64cf2ee03be835d92f5d4d6d82eda3703a27f126",
                "3a15428971185f590bc44db5aff018bc86309ffdab65a76c94a08b0be0922217",
                "2f7ec28c4f984df0b92a09acee9ee4ede43ed268cb3567fde80ce93593ee9f5c",
            )
            _fft_parity_check(transforms, reference, (map(vec, _fft_parity_samples(n, 1)) for n in 1:1100))
        end
        @testset "matrices" begin
            reference = (
                "cfac45174513c49e62fcf5eb5ca34106e7600f5d2c4277668ca8eb33c063e6ef",
                "549d9de282ff84a8101ca8d1d93ea146a34a774c787ec12ce1c38bcd42745bf5",
                "725ffa1334cd665f661f34f259243ab1ac63b1951525d1827e3e95b00bce2b95",
                "2ce78df848e4b81caa0251ba3b501dff6cda9e8d8a1e0c24f0da1ecd4d57ec6b",
                "7505b618cbb11dc0774c03a77fd970b6236cd8e06fb66ae8caa916b9835e13b8",
            )
            lengths = (1, 2, 3, 4, 5, 8, 16, 17, 31, 32, 33, 63, 64, 65, 96,
                       127, 128, 129, 257, 509, 1024, 1097)
            _fft_parity_check(transforms, reference, (_fft_parity_samples(n, k) for n in lengths for k in 1:13))

            # Single-thread MATLAB transforms eight columns together and the ninth alone.
            x = [mod(i*j + i^2*j^2, 23)/19 + mod(i + 2*j, 7)/11 for i in 1:32, j in 1:9]
            y = mfft(x)
            batch = ChebfunMultivariate.FFTW.rfft(x[:, 1:8], 1)
            @test isequal(y[1:size(batch, 1), 1:8], batch)
            @test isequal(y[:, 9], mfft(x[:, 9]))
            symmetric = [x[1:17, :]; x[16:-1:2, :]]
            restored = mifft(symmetric)
            # Hash of the first eight columns from MATLAB R2025a ifft.
            hash = SHA2_256_CTX()
            _fft_parity_update!(hash, restored[:, 1:8])
            @test bytes2hex(digest!(hash)) == "96ba44aeec1ee2d083358a5f0a630ecad4346b40f09ee371669e28a959796cf6"
            @test isequal(restored[:, 9], mifft(symmetric[:, 9]))
        end
        @testset "tensor transforms" begin
            cases = (
                (17, false, "c50f8a4dd3668091fd760a912d4e1482c10ba024ad8f950d6ddc2a142e1562ad",
                            "714ffd98e88199ca537f9b74e3e68cd71d28c4b923fa3f1d83199e223b5ae8c2"),
                (17, true,  "ba0db2999c2f839c7555d5b2a7f7f26ce559cffa4e6e271b8e1a09926f4b9b2c",
                            "158ab690f6961141103eb0edd3f63cf6787785fe1e10908cddabc359f53dc504"),
                (33, false, "db9b5e56ebb7852581a7452e46cc3c84218a3c81d38d079e26bd63018b56bd66",
                            "2ee5010a896d73da617b55d9a3441653f394131f1b7f08197262cff6b1022638"),
                (33, true,  "1075a332a00f2028378cab5318fdb6daa8c186d28a60dac4810e8fcf99804877",
                            "9fe678d6c20b87e93620e40db865122ee07b05c56f7d6fa73052b97cf8af8d18"),
            )
            for (n, iscomplex, forward, backward) in cases
                x = reshape(first(_fft_parity_samples(n, n*n)), n, n, n)
                y = iscomplex ? complex.(x, reverse(x; dims=3) ./ 7) : x
                for tech in (ChebFun3, ChebFun3t)
                    @testset "$tech $(eltype(y)) $(n)³" begin
                        transforms = (
                            "vals2coeffs" => a -> vals2coeffs(tech, a),
                            "coeffs2vals" => a -> coeffs2vals(tech, a),
                        )
                        _fft_parity_check(transforms, (forward, backward), ((y,),))
                    end
                end
            end
        end
        @testset "ChebTech1 with explicitly complex input" begin
            # MATLAB R2025a num2hex output for complex([-1; 2; 3; 4; 5], 0).
            x = complex.([-1.0, 2.0, 3.0, 4.0, 5.0])
            forward = vals2coeffs(ChebTech1, x)
            backward = coeffs2vals(ChebTech1, x)
            @test eltype(forward) === ComplexF64
            @test eltype(backward) === ComplexF64
            @test reinterpret(UInt64, forward) == [
                0x4004cccccccccccd, 0x0000000000000000, 0x400605a90c73ab79, 0xbca0000000000000,
                0xbfe4b5f949465d53, 0x0000000000000000, 0x3fe4cb7bfb4961af, 0x0000000000000000,
                0xbfcfa4b1f1e64219, 0x3c70000000000000,
            ]
            @test reinterpret(UInt64, backward) == [
                0xbff47f75adcf3719, 0xbc926ddac0f27480, 0xc00abf72a626417e, 0xbca8d0c80a59a043,
                0x3ff0000000000000, 0x3cc0ecd3e3fb263e, 0xc021339af20e6448, 0xbccbeb4fcabf8117,
                0x401ce6cca2a3b716, 0x3cc4000000000000,
            ]
        end
        cases = (
            (ChebTech1, (16, 17, 32, 33, 63, 64, 65),
                "728ed5525de00431186fffc33fccdbd916c173a3835451bf9fe768f3e55468c6",
                "66bea42bfda5fab359c6c91e1148672b072b3c276e50658cff5751e77cf8b23c"),
            (ChebTech2, (16, 17, 32, 33, 63, 64),
                "608f66b65e6d5e3cb66ce17057cfc7f7e159c8d2ffd71682216cb6a3be47da89",
                "d36ec289828eb39fd82a1f26616cfdeafa34178ba18c06e26f1b1f5ad3810542"),
            (TrigTech, (16, 17, 32, 33, 63, 64),
                "bc4671e13fdafaf9463e594e9c061f082a034e0409dfd9e7f44cf286f237ba78",
                "2bd175a00b2229f5464239bb42f34114b31ab0b67678c112a2993231b0483af4"),
        )
        for (tech, lengths, forward, backward) in cases
            @testset "$tech transforms" begin
                transforms = (
                    "vals2coeffs" => a -> vals2coeffs(tech, a),
                    "coeffs2vals" => a -> coeffs2vals(tech, a),
                )
                for (transform, expected) in zip(transforms, (forward, backward))
                    inputs = ((a,) for n in lengths for k in (1, 9) for a in _fft_parity_samples(n, k))
                    _fft_parity_check((transform,), (expected,), inputs)
                end
            end
        end
    end
end
