using Chebfun, LinearAlgebra, Test

@testset "MATLAB benchmark lengths at eight FFTW threads" begin
    fftw = Chebfun.FFTW
    # These lengths come from the R2025a reference in benchmark/cases.toml.
    if fftw.fftw_provider == "fftw" && fftw.version == v"3.3.11"
        fft_threads = fftw.get_num_threads()
        blas_threads = BLAS.get_num_threads()
        try
            BLAS.set_num_threads(8)
            fftw.set_num_threads(8)

            gaussian = chebfun(x -> exp(-x^2), [-Inf, Inf])
            @test length(gaussian) == 123

            f = chebfun(x -> exp(-4*x^2)*sin(169*x+.25), collect(-1:1/64:1))
            @test length(diff(f, 2)) == 1699

            rhs = ballfun((x, y, z) -> 4*x)
            bc = (x, y, z) -> x
            @test size(helmholtz(rhs, 2, bc, 39, 40, 41)) == (2, 3, 3)
            @test length(cheb.gallery("runge")) == 187
            @test fftw.get_num_threads() == 8
            @test BLAS.get_num_threads() == 8
        finally
            fftw.set_num_threads(fft_threads)
            BLAS.set_num_threads(blas_threads)
        end
    end
end
