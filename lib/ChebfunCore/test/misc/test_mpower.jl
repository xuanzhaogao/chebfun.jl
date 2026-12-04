using ChebfunCore, Test
using ChebfunCore: mpower

@testset "MATLAB elementwise power" begin
    # R2025a double results. isequal checks the sign of zeros and the
    # placement of NaNs, and the type check covers real/complex storage.
    cases = Tuple{Number,Number,Number}[
        (-4.0, Inf, Inf),
        (-1.0, -Inf, 1.0),
        (-0.25, Inf, 0.0),
        (-0.0, -3, -Inf),
        (-0.0, 0.5, 0.0),
        (0im, -1, Inf),
        (complex(-0.0, -0.0), -1, -Inf),
        (-4.0, NaN, NaN),
        (1.0, NaN, NaN),
        (NaN, 0, NaN),
        (complex(-4.0, -0.0), 0.5, 2.0im),
        (-4.0, 1.5, complex(-0.0, -8.0)),
        (-Inf, 0.5, complex(0.0, Inf)),
        (im, -3, 1.0im),
        (im, 2, -1.0),
        (complex(-0.0, -1.0), 5, complex(0.0, -1.0)),
        (1.0 - im, 6, complex(-0.0, 8.0)),
        (im, -Inf, complex(NaN, NaN)),
        (-1 + im, -Inf, 0.0),
        (complex(0.0, Inf), -1.5, -0.0),
        (complex(0.0, Inf), 3, complex(0.0, -Inf)),
        (complex(-1.0, Inf), -2.5, 0.0),
        (complex(Inf, Inf), 2, complex(0.0, Inf)),
        (complex(0.0, NaN), -1, complex(0.0, NaN)),
        (complex(Inf, 1.0), NaN, NaN),
        (complex(NaN, 1.0), 0, complex(NaN, NaN)),
        (0.0, 1 + im, 0.0),
        (0.0, complex(1.0, Inf), complex(NaN, NaN)),
        (1.0, complex(Inf, 1.0), complex(NaN, NaN)),
        (-4.0, complex(0.0, Inf), 0.0),
        (-im, complex(1.0, Inf), complex(Inf, -Inf)),
        (0.0, complex(Inf, Inf), 0.0),
        (Inf, complex(-1.0, Inf), 0.0),
        (-4.0, complex(Inf, -Inf), complex(NaN, NaN)),
        (-4.0, complex(Inf, Inf), 0.0),
        (-1e300, complex(Inf, Inf), complex(NaN, NaN)),
        (-exp(pi), complex(Inf, -Inf), Inf),
        (-exp(-pi), complex(-Inf, -Inf), Inf),
        (1.0, complex(-Inf, Inf), NaN),
        (0.6 + 0.8im, complex(-Inf, -1.0), 0.0),
        (0.6 + 0.8im, complex(0.0, -Inf), complex(NaN, NaN)),
        (complex(-0.0, 1.0), 1, complex(-0.0, 1.0)),
        (complex(-0.0, 1.0), 5, complex(-0.0, 1.0)),
        (complex(Inf, 1.0), 1.25, complex(Inf, Inf)),
        (im, 2.0^63, 1.0),
        (complex(1e300, 1e300), 2, complex(0.0, Inf)),
        (complex(1e300, 1e300), -4, -0.0),
        (complex(0.0, 1e-300), -2, Inf),
        (-1e-300, -1.5, -Inf),
        (-1e160, -1.99, 0.0),
        (-Inf, 400im, complex(NaN, NaN)),
        (1e-300im, complex(1e308, 1e308), 0.0),
        (complex(-1e-300, 1e-300), -1.5, -Inf),
        (complex(-1e-300, 1e-300), 5.5, -0.0),
        (complex(-1.0, 1e308), -1, complex(-0.0, -1e-308)),
        (complex(-floatmax(), 1e308), -1, -0.0),
        (0.5im, complex(1024.0, 0.25),
         complex(0x0.2a91502c903b8p-1022, -0x0.07737de1e12bcp-1022)),
        (-4.0, complex(1e308, 1e308), complex(NaN, NaN)),
        (nextfloat(0.0), complex(1e308, Inf), 0.0),
    ]
    for (x, p, expected) in cases
        result = mpower(x, p)
        @test typeof(result) === typeof(expected)
        @test isequal(result, expected)
        for result in (mpower([x, x], p), mpower(x, [p p]), mpower([x, x], [p p]))
            @test eltype(result) === typeof(expected)
            @test all(y -> isequal(y, expected), result)
        end
    end

    # The magnitude overflows in R2025a, but the imaginary component does not.
    p = complex(-1024.0, -0.25)
    for y in (mpower(0.5im, p), mpower([0.5im, 0.5im], p)...,
              mpower(0.5im, [p p])..., mpower([0.5im, 0.5im], [p p])...)
        @test real(y) === Inf
        @test imag(y) ≈ 4.590419463590712e307 rtol = 5eps()
    end

    x = [-4.0, -1.0, -0.25]
    @test isequal(mpower(x, Inf), [Inf, 1.0, 0.0])
    @test isequal(mpower(x, -Inf), [0.0, 1.0, Inf])
    @test isequal(mpower([0im, 1im], -1), ComplexF64[Inf, -im])
    @test isequal(mpower([-4.0, Inf], [0.5 NaN]), ComplexF64[2im NaN; Inf NaN])
    @test mpower(complex(0.0, 1e300), 1 + im) ≈
          complex(7.611270197680167e298, 1.934445007270983e299) rtol = 5eps()
    @test mpower(-1e-300, 0.875) ≈
          complex(-2.9215636063474332e-263, 1.2101512690847573e-263) rtol = 5eps()

    @test isequal(mpower(1.0, zeros(0, 3)), zeros(0, 3))
    @test typeof(mpower(1.0, zeros(0, 3))) === Matrix{Float64}
    @test mpower(zeros(ComplexF64, 0, 1), -1) isa Matrix{Float64}
    @test mpower(zeros(0, 3), 1im) isa Matrix{Float64}
    @test mpower(zeros(ComplexF64, 0, 1), fill(1im, 1, 3)) isa Matrix{Float64}
    @test size(mpower(zeros(ComplexF64, 0, 1), fill(1im, 1, 3))) == (0, 3)
end
