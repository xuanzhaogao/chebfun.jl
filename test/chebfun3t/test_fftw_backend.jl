using Chebfun, Test

@testset "standalone FFTW matrix batching" begin
    standalone = get(ENV, "CHEBFUN_TEST_FFTW_LIBRARY", "")
    if isfile(standalone)
        previous = Chebfun.use_fftw_library(standalone)
        try
            # Single-thread MATLAB transforms eight columns together and the ninth alone.
            x = [mod(i * j + i^2 * j^2, 23) / 19 + mod(i + 2 * j, 7) / 11
                 for i in 1:32, j in 1:9]
            batch = Chebfun._fft_exec_many(:r2c, view(x, :, 1:8))
            y = Chebfun.mfft(x)
            @test isequal(y[1:17, 1:8], batch[1:17, :])
            @test isequal(y[:, 9], Chebfun.mfft(x[:, 9]))

            symmetric = [x[1:17, :]; x[16:-1:2, :]]
            batch_inverse = Chebfun._fft_exec_many(:c2r, view(symmetric, :, 1:8)) ./ 32
            restored = Chebfun.mifft(symmetric)
            @test isequal(restored[:, 1:8], batch_inverse)
            @test isequal(restored[:, 9], Chebfun.mifft(symmetric[:, 9]))
        finally
            Chebfun.use_fftw_library(previous)
        end
    else
        @test_skip isfile(standalone)
    end
end
