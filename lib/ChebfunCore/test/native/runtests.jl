using Test
using ChebfunCore
using LinearAlgebra, FFTW

@testset "native Chebyshev series" begin
    include("test_series.jl")
    include("test_options.jl")
    include("test_evaluation.jl")
    include("test_adaptive.jl")
    include("test_arithmetic.jl")
    include("test_calculus.jl")
    include("test_queries.jl")
end
