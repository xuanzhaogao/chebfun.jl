using Test
using ChebfunCore
using LinearAlgebra, FFTW

@testset "native Chebyshev series" begin
    include("test_series.jl")
    include("test_options.jl")
    include("test_evaluation.jl")
end
