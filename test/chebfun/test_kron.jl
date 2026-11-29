# Port of tests/chebfun/test_kron.m
using Chebfun, Test, LinearAlgebra

@testset "chebfun/kron" begin
    pref = chebfunpref()
    # needs chebfun2: chebfun2 component (cheb2Prefs, chebfun2, outerProduct, norm)
    @test_broken begin
        tol = 200 * pref.cheb2Prefs.chebfun2eps

        ## Kronecker products resulting in CHEBFUN2 objects
        # Rank 1 chebfun2
        f = chebfun(x -> x^2, pref)
        g = chebfun(y -> sin(y), pref)
        h1 = chebfun2((x, y) -> x^2 * sin(y))
        h2 = chebfun2((x, y) -> y^2 * sin(x))
        pass = Bool[]
        push!(pass, norm(h1 - kron(f', g)) < tol)
        push!(pass, norm(h2 - kron(f, g')) < tol)
        push!(pass, norm(h1 - g * f') < tol)
        push!(pass, norm(h2 - f * g') < tol)

        # Different domain in x and y
        d = [-2, pi, -pi, 2]
        f = chebfun(x -> x^2, d[1:2], pref)
        g = chebfun(y -> sin(y), d[3:4], pref)
        h1 = chebfun2((x, y) -> x^2 * sin(y), d)
        h2 = chebfun2((x, y) -> y^2 * sin(x), [d[3:4]; d[1:2]])
        push!(pass, norm(h1 - kron(f', g)) < tol)
        push!(pass, norm(h2 - kron(f, g')) < tol)
        push!(pass, norm(h1 - g * f') < tol)
        push!(pass, norm(h2 - f * g') < tol)

        # Quasimatrices and rank 4 chebfun2
        x = chebfun(x -> x, [-1, 1], pref)
        F = [1 x x .^ 2 x .^ 4]
        G = [1 cos(x) sin(x) x .^ 5]
        h1 = chebfun2((x, y) -> 1 + x * cos(y) + x^2 * sin(y) + x^4 * y^5)
        h2 = chebfun2((x, y) -> 1 + y * cos(x) + y^2 * sin(x) + y^4 * x^5)
        push!(pass, norm(h1 - kron(F', G)) < tol)
        push!(pass, norm(h2 - kron(F, G')) < tol)
        push!(pass, norm(h1 - G * F') < tol)
        push!(pass, norm(h2 - F * G') < tol)

        # Different domains and quasimatrices
        x = chebfun(x -> x, [-2, 1], pref)
        y = chebfun(x -> x, [-1, 1], pref)
        d = [-2, 1, -1, 1]
        F = [1 x x .^ 2 x .^ 4]
        G = [1 cos(y) sin(y) y .^ 5]
        h1 = chebfun2((x, y) -> 1 + x * cos(y) + x^2 * sin(y) + x^4 * y^5, d)
        h2 = chebfun2((x, y) -> 1 + y * cos(x) + y^2 * sin(x) + y^4 * x^5, [d[3:4]; d[1:2]])
        push!(pass, norm(h1 - kron(F', G)) < tol)
        push!(pass, norm(h2 - kron(F, G')) < tol)
        push!(pass, norm(h1 - G * F') < tol)
        push!(pass, norm(h2 - F * G') < tol)
        all(pass)
    end
end
