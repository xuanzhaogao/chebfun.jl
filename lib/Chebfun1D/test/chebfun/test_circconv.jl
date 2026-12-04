# Port of tests/chebfun/test_circconv.m
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random

@testset "chebfun/circconv" begin
    pref = chebfunpref()
    seedRNG(6178)
    x = 2 * rand() - 1

    # Check operation in the face of empty arguments.
    f = chebfun()
    g = chebfun()
    @test isempty(circconv(f, g)) && isempty(circconv(g, f))

    function errmsg(fn)
        try
            fn()
            return ""
        catch ME
            return ME isa ChebfunError ? ME.message : string(ME)
        end
    end

    # No support for quasimatrices.
    f = chebfun(x -> [cos(10 * x), sin(6 * x)], [-pi, pi], "periodic")
    @test lowercase(errmsg(() -> circconv(f, f))) == lowercase("No support for array-valued CHEBFUN objects.")

    # No support for Chebyshev-based CHEBFUN objects.
    f = chebfun(x -> sin(20 * x), [-pi, pi])
    g = chebfun(x -> cos(cos(x)), [-pi, pi], "periodic")
    @test lowercase(errmsg(() -> circconv(f, g))) == lowercase("No support for Chebyshev-based CHEBFUN objects.")

    # Check domains.
    f = chebfun(x -> sin(20 * x), [-2 * pi, pi], "periodic")
    g = chebfun(x -> cos(cos(x)), [-pi, pi], "periodic")
    @test lowercase(errmsg(() -> circconv(f, g))) == lowercase("Domains of f and g must match.")
end
