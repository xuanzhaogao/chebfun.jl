using Chebfun, Test
import Libdl

@testset "standalone FFTW matrix batching" begin
    standalone = get(ENV, "CHEBFUN_TEST_FFTW_LIBRARY", "")
    if isempty(standalone)
        versioned = if Sys.isapple()
            "libfftw3.3.dylib"
        elseif Sys.iswindows()
            "libfftw3-3.dll"
        else
            "libfftw3.so.3"
        end

        # Resolve names before FFTW.jl loads a library with the same name.
        names = (versioned, "libfftw3.$(Libdl.dlext)")
        probe = """
            using Libdl
            name = find_library($(repr(names)))
            isempty(name) || print(dlpath(name))
            """
        standalone = read(`$(Base.julia_cmd()) --startup-file=no -e $probe`, String)
        if !isempty(standalone)
            is_bundled = Libdl.dlopen(standalone) do handle
                handle == Libdl.dlopen(Chebfun.FFTW.libfftw3)
            end
            is_bundled && (standalone = "")
        end
    end

    if isempty(standalone)
        @test_skip !isempty(standalone)
    else
        previous = Chebfun.use_fftw_library(standalone)
        try
            Chebfun._fft_matlab_batching() || error("Expected a standalone FFTW library: $standalone")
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
    end
end
