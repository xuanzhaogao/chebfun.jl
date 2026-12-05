@testset "parallel series kernels" begin
    serial = ExecutionOptions(threading=:serial)
    fftw_threads = FFTW.version >= v"3.3.9" ? FFTW.get_num_threads() : nothing
    blas_threads = BLAS.get_num_threads()

    n = 16385
    x = chebpts(ChebTech2, n)
    u = [cos(j * acos(t)) for t in x, j in 1:16]
    f = from_values(Chebyshev2, u; execution=serial)
    @test from_values(Chebyshev2, u) == f
    @test samplevalues(f) == samplevalues(f; execution=serial)
    @test maximum(abs, samplevalues(f) - u) <= 16eps()

    c = [sin(k+j)/(1+80-k) for k in 1:80, j in 1:4]
    rootsfit = from_coefficients(Chebyshev2, c)
    r = roots(rootsfit; execution=serial)
    @test roots(rootsfit) == r

    c = zeros(ComplexF64, 65, 4)
    for j in 1:4
        c[33-(4+j), j] = c[33+(4+j), j] = 0.5
    end
    f = from_coefficients(FourierSeries, c; real_output=Val(true))
    rr = roots(f; execution=serial)
    @test roots(f) == rr
    x = collect(range(-0.999, 0.999; length=16384))
    legacy = TrigTech(f)
    y = legacy(x)
    previous = set_threading!(false)
    try
        @test legacy(x) == y
        @test from_values(Chebyshev2, u) == from_values(Chebyshev2, u; execution=serial)
        @test roots(rootsfit) == r
        @test roots(f) == rr
    finally
        set_threading!(previous)
    end
    fftw_threads === nothing || @test FFTW.get_num_threads() == fftw_threads
    @test BLAS.get_num_threads() == blas_threads
end
