# Port of tests/misc/test_randnfundisk.m
# The statistical checks of the MATLAB test hold for MATLAB's random draws
# after rng(0) (they fail for about one seed in five, in MATLAB as in Julia).
# Julia's random streams differ from MATLAB's, so the random coefficients of
# RANDNFUN2 drawn by MATLAB are embedded (randnfundisk_matlab_draws.jl) and
# the random CHEBFUN2s are built from them exactly as randnfun2 does; the
# rest of RANDNFUNDISK (sampling on the polar grid, DISKFUN construction) is
# then run on them.  A Julia-seeded randnfundisk is also checked to run.
using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, ChebfunGeometries, Test, Random
using ChebfunMultivariate: _sa_meshgrid as meshgrid
using ChebfunCore: mround
include(joinpath(@__DIR__, "randnfundisk_matlab_draws.jl"))
@testset "misc/randnfundisk" begin
    # randnfun2(lambda, dom, 'trig') with the random coefficients c:
    randnfun2_trig = function (c, lambda, dom)
        m = mround(Int, (dom[2] - dom[1]) / lambda)
        n = mround(Int, (dom[4] - dom[3]) / lambda)
        x, y = meshgrid(-m:m, -n:n)
        if m > 0 && n > 0
            c = c .* (((x ./ m) .^ 2 .+ (y ./ n) .^ 2) .<= 1)  # confine to a disk for isotropy
        end
        c = c ./ sqrt(count(!iszero, c))                     # ensure var = 1 at each point
        return real(chebfun2(c, dom, "coeffs", "trig"))
    end
    dom = 1.25 .* [-1, 1, -1, 1]

    # rng(0); f = randnfundisk(.2)  (lambda <= 1: trig case)
    fsquare = randnfun2_trig(RANDNFUNDISK_R1 .+ 1im .* RANDNFUNDISK_I1, 0.2, dom)
    f = ChebfunGeometries._randnfundisk_sample(fsquare)
    @test abs(mean2(f .^ 2) - 1) < 0.1
    @test abs(mean2(f)) < 0.1

    # f = randnfundisk(40)  (lambda > 1: randnfun2 restricted from a larger domain)
    lambda = 40
    m = mround(Int, 1.2 * (dom[2] - dom[1]) / lambda + 2)
    n = mround(Int, 1.2 * (dom[4] - dom[3]) / lambda + 2)
    dom2 = [dom[1], dom[1] + m * lambda, dom[3], dom[3] + n * lambda]
    fsquare = randnfun2_trig(RANDNFUNDISK_R2 .+ 1im .* RANDNFUNDISK_I2, lambda, dom2)
    fsquare = restrict(fsquare, dom)
    f = ChebfunGeometries._randnfundisk_sample(fsquare)
    d = max2(f) - min2(f)
    @test (d < 0.5) & (d > 0.001)

    # The complete function with Julia's random numbers:
    Random.seed!(0)
    f = randnfundisk(0.2)
    @test f isa DiskFun && isreal(f) && !isempty(f)
end
