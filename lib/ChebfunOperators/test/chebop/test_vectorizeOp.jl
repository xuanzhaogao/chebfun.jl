# Port of tests/chebop/test_vectorizeOp.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

const _chebop_test_productAlias = *

@testset "chebop/vectorizeOp" begin
    # Test that the CHEBOP vectorization method works as expected
    # Check handle identity in place of MATLAB’s source-string comparisons.

    ## Setup
    # Domain and some of CHEBFUNs
    d = [1, 3]
    x = chebfun(x -> x, d)
    f = exp(sin(4 * x))
    g = cos(x .^ 2) .^ 2
    h = 1 ./ (5 + x .^ 2)
    u = sin(5 * x .^ 2)
    v = exp(x / 2)
    # Some parameters
    b = 4 * pi
    c = -5 * exp(1)

    ## Simple case, already vectorized
    fun = u -> diff(u, 2) + b .* u .^ 3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The dotted power is wrapped for numeric arguments and agrees on ChebFuns.
    exactFun = fun
    @test vecFun !== fun
    @test norm(exactFun(u) - vecFun(u)) == 0

    ## Simple case, already vectorized, with both x and u
    fun = (x, u) -> diff(u, 2) + b .* u .^ 3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The dotted power is wrapped for numeric arguments and agrees on ChebFuns.
    exactFun = fun
    @test vecFun !== fun
    @test norm(exactFun(x, u) - vecFun(x, u)) == 0

    ## Vectorization needed, scalar case
    fun = u -> diff(u, 2) + b * u^3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun !== fun
    # The answer we expect
    exactFun = u -> diff(u, 2) + b .* u .^ 3
    @test norm(exactFun(u) - vecFun(u)) == 0

    ## Vectorization needed, scalar case with both x and u
    fun = (x, u) -> diff(u, 2) + b * u^3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun !== fun
    # The answer we expect
    exactFun = (x, u) -> diff(u, 2) + b .* u .^ 3
    @test norm(exactFun(x, u) - vecFun(x, u)) == 0

    ## Vectorization needed, scalar case with a CHEBFUN
    fun = u -> diff(u, 2) + f * u^3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun !== fun
    # The answer we expect
    exactFun = u -> diff(u, 2) + f .* u .^ 3
    @test norm(exactFun(u) - vecFun(u)) == 0

    ## Vectorization needed, scalar case with a CHEBFUN, both x and u
    fun = (x, u) -> diff(u, 2) + f * u^3
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun !== fun
    # The answer we expect
    exactFun = (x, u) -> diff(u, 2) + f .* u .^ 3
    @test norm(exactFun(x, u) - vecFun(x, u)) == 0

    ## System case, already vectorized
    fun = (x, u, v) -> [diff(u, 2) + b .* u .^ 3 + v .* u ./ h; diff(v, 2) + v .^ 2 ./ c + g .* u ./ v]
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    # The dotted powers are wrapped for numeric arguments and agree on ChebFuns.
    exactFun = fun
    @test vecFun !== fun
    @test norm(exactFun(x, u, v) - vecFun(x, u, v)) == 0

    ## System case, partially vectorized
    fun = (x, u, v) -> [diff(u, 2) + b * u .^ 3 + v .* u / h; diff(v, 2) + v .^ 2 ./ c + g * u ./ v]
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun !== fun
    # The answer we expect
    exactFun = (x, u, v) -> [diff(u, 2) + b .* u .^ 3 + v .* u ./ h;
                             diff(v, 2) + v .^ 2 ./ c + g .* u ./ v]
    @test norm(exactFun(x, u, v) - vecFun(x, u, v)) == 0

    ## System case, no vectorization
    fun = (x, u, v) -> [diff(u, 2) + b * u^3 + v * u / h; diff(v, 2) + v^2 / c + g * u / v]
    # Automatically vectorized
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun !== fun
    # The answer we expect
    exactFun = (x, u, v) -> [diff(u, 2) + b .* u .^ 3 + v .* u ./ h;
                             diff(v, 2) + v .^ 2 ./ c + g .* u ./ v]
    @test norm(exactFun(x, u, v) - vecFun(x, u, v)) == 0

    ## For a function handle, will get the same results
    s = sin
    sVec = chebop_vectorizeOp(s)
    @test sVec === s
    @test norm(s(u) - sVec(u)) == 0

    # Vector arguments, a captured coefficient, and a runtime exponent.
    fun = (u, p) -> b * u^p
    vecFun = chebop_vectorizeOp(fun)
    @test vecFun([1, 2, 3], 2) == b .* [1, 4, 9]

    # A named call to the same function is outside the operator rewrite.
    fun = u -> _chebop_test_productAlias([1 2; 3 4], u)
    @test chebop_vectorizeOp(fun) === fun
    @test chebop_vectorizeOp(fun)([1, 2]) == [5, 11]

    # MATLAB vectorizes the anonymous callback in cellfun as well.
    fun = xs -> map(y -> y*y, xs)
    @test chebop_vectorizeOp(fun)([[1.0, 2.0]]) == [[1.0, 4.0]]

    fun = xs -> map(y -> y .* y, xs)
    @test chebop_vectorizeOp(fun) === fun

    fun = xs -> begin
        matrixProduct(y) = [1 2; 3 4] * y
        map(matrixProduct, xs)
    end
    @test chebop_vectorizeOp(fun)([[1, 2]]) == [[5, 11]]

    # Captures carry through multiple levels of anonymous callbacks.
    fun = xs -> map(ys -> map(y -> b*y^2, ys), xs)
    @test chebop_vectorizeOp(fun)([[[1.0, 2.0]]]) == [[b .* [1.0, 4.0]]]
end

@testset "chebop/vectorizeOp static parameters" begin
    A = [2 3; 4 5]
    B = [1 2; 3 4]
    build(a::T) where {T} = xs -> map((x::T) -> a * x, xs)
    @test chebop_vectorizeOp(build(A))([B]) == [A .* B]

    mapSquares = xs -> map(function (x::T) where {T<:AbstractMatrix}
        T(x * x)
    end, xs)
    squares = chebop_vectorizeOp(mapSquares)
    C = Float64.(B)
    @test squares(Any[A, C, A]) == [A .* A, C .* C, A .* A]
    @test map(typeof, squares(Any[A, C])) == [typeof(A), typeof(C)]
    @test_throws MethodError squares([1])

    optional = chebop_vectorizeOp(function (x::Union{Nothing,T}, a) where {T<:Real}
        (a * a, @isdefined(T) ? T : nothing)
    end)
    @test optional(nothing, A) == (A .* A, nothing)
    @test optional(1, A) == (A .* A, Int)
end

@testset "chebop/vectorizeOp numeric powers" begin
    runtimePower = chebop_vectorizeOp((a, p) -> a^p)
    @test runtimePower(2, -1) == 0.5
    @test runtimePower([-4, 4], 0.5) == [2im, 2]
    @test runtimePower(Number[-4, 4 + 0im], 0.5) == [2im, 2]
    mixedPower = runtimePower([-4, 4], [0.5 -1])
    @test mixedPower == [2im -0.25; 2 0.25]
    @test eltype(mixedPower) === ComplexF64
    @test runtimePower(-4, [0.5, -1]) == [2im, -0.25]
    @test runtimePower(1 + im, -1) == 0.5 - 0.5im
    @test runtimePower([1 + im, 2im], -1) == [0.5 - 0.5im, -0.5im]

    # Julia's literal_pow computes the square of the reciprocal for ^-2.
    literalPower = chebop_vectorizeOp(a -> a^-2)
    @test literalPower(0.9) == ChebfunCore.mpower(0.9, -2)
    @test literalPower([0.9, 7.0]) == ChebfunCore.mpower([0.9, 7.0], -2)
    reciprocal = chebop_vectorizeOp(a -> a^-1)
    @test isequal(reciprocal(complex(0.0)), Inf)
    @test isequal(reciprocal([0im, 1im]), ComplexF64[Inf, -im])
    @test isequal(runtimePower([-4, -1, -0.25], Inf), [Inf, 1.0, 0.0])
    @test isequal(runtimePower([0.0, Inf], [complex(Inf, Inf), complex(-1.0, Inf)]), [0.0, 0.0])
    @test isequal(runtimePower(-4.0, complex(Inf, -Inf)), complex(NaN, NaN))
    @test isequal(chebop_vectorizeOp(a -> a^2)(complex(1e300, 1e300)), complex(0.0, Inf))
end

@testset "chebop/vectorizeOp dotted numeric powers" begin
    reciprocal = chebop_vectorizeOp(a -> a .^ -1)
    @test reciprocal(complex(0.0)) === Inf
    @test isequal(reciprocal([0im, 1im]), ComplexF64[Inf, -im])

    runtimePower = chebop_vectorizeOp((a, p) -> a .^ p)
    @test isequal(runtimePower([-4, -1, -0.25], Inf), [Inf, 1.0, 0.0])
    @test isequal(runtimePower([-4, 4], 0.5), ComplexF64[2im, 2])

    # The power is inside a fused Julia broadcast on both sides.
    fused = chebop_vectorizeOp((a, p) -> 1 .+ identity.(a) .^ identity.(p))
    @test isequal(fused([-4, 4], [0.5 -1]), ComplexF64[1+2im 0.75; 3 1.25])
end

_chebop_test_lateCoefficient(x) = 1.0

function _chebop_test_vectorizeLateMethod()
    d = [0, 1]
    N = chebop((x, u) -> 2 * _chebop_test_lateCoefficient(x) * u, d)
    Ndotted = chebop((x, u) -> 2 .* _chebop_test_lateCoefficient(x) .* u, d)
    @eval _chebop_test_lateCoefficient(x::ChebFun) = 2.0

    # The current call retains its world. A subsequent top-level solve sees
    # the added method. The same operator can be called in both worlds.
    @test (N \ 4)(0.5) == 2.0
    Base.invokelatest() do
        @test (Ndotted \ 4)(0.5) == 1.0
        @test (N \ 4)(0.5) == 1.0
    end
    @test (N \ 4)(0.5) == 2.0
end

@testset "chebop/vectorizeOp late method" begin
    _chebop_test_vectorizeLateMethod()
end
