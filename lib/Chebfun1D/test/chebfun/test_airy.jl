# Port of tests/chebfun/test_airy.m
# (Numeric MATLAB airy(K, z, 0) is airyai, airyaiprime, airybi, airybiprime
# for K = 0, 1, 2, 3.  The MATLAB < R2013a branch is skipped.  The MATLAB loop
# variable `im` is `imflag` here.)
using ChebfunCore, Chebfun1D, Test, LinearAlgebra, Random, SpecialFunctions
using SpecialFunctions: airy
using ChebfunCore: linspace, mnorm

@testset "chebfun/airy" begin
    # Grab some preferences
    pref = chebfunpref()

    airyref(K, z) = K == 0 ? airyai(z) : K == 1 ? airyaiprime(z) :
                    K == 2 ? airybi(z) : airybiprime(z)

    # Choose a domain:
    a = -1
    b = 5

    # Make a linear chebfun:
    x = chebfun(x -> x, [a, b], pref)

    # Make a test space:
    xx = linspace(a, b, 100)

    # Test using x and (1+1i)*x;
    for imflag in (0, 1)
        # (MATLAB: (1 + im*1i) is the real number 1 when im = 0.)
        c = imflag == 0 ? 1.0 : 1.0 + 1.0im

        # Test each of the K options of AIRY().
        for K in 0:3
            # [TODO] Implement scale = 1 (requires SINGFUNS)
            for scale in (0,)
                F = z -> airy(K, c * z, scale)
                f = F(x)
                @test mnorm(feval(f, xx) - airyref.(K, c .* xx), Inf) <
                      1e2 * maximum(eps() * vscale(f))          # pass(im+1, k)
            end
        end
    end
end
