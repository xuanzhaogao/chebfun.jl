using Chebfun, Test
using Chebfun: mpower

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

    x = [-4.0, -1.0, -0.25]
    @test isequal(mpower(x, Inf), [Inf, 1.0, 0.0])
    @test isequal(mpower(x, -Inf), [0.0, 1.0, Inf])
    @test isequal(mpower([0im, 1im], -1), ComplexF64[Inf, -im])
    @test isequal(mpower([-4.0, Inf], [0.5 NaN]), ComplexF64[2im NaN; Inf NaN])
end
