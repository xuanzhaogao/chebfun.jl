# Port of the top-level function randnfundisk.m.

"""
    f = randnfundisk(lambda = 1)

Smooth random function on the unit disk (port of randnfundisk.m): a
DISKFUN of maximum frequency about 2pi/lambda and standard normal
distribution N(0,1) at each point.  F is obtained by restricting output of
RANDNFUN2 to the unit disk.

Example: `f = randnfundisk(0.5)`.
"""
function randnfundisk(lambda = 1)
    if lambda > 1
        fsquare = randnfun2(lambda, 1.25 .* [-1, 1, -1, 1])         # correct in principle
    else
        fsquare = randnfun2(lambda, 1.25 .* [-1, 1, -1, 1], "trig")  # much faster
    end
    return _randnfundisk_sample(fsquare)
end

# The second part of randnfundisk.m: sample the random CHEBFUN2 on [-1.25,
# 1.25]^2 on a polar grid and construct the DISKFUN.
function _randnfundisk_sample(fsquare)
    # Sample fsquare over a polar tensor product grid that is dense enough to
    # resolve fsquare to machine precision.
    m, n = length(fsquare; nargout = 2)
    m = max(m, n)

    # Not sure about this multipliers:  Idea is that Chebyshev expansions
    # require roughly pi/2 times the resolution as a Fourier expansion. The
    # sqrt(2) comes from the maximum length of a Cartesian square grid cell.
    # The 1.25 comes from the fact that the fsquare is over a grid that is
    # 1.25 times bigger than a grid from [-1,1] (this number seems especially
    # suspect).
    n = mround(Int, 1.25 * m * sqrt(2) * pi / 2)
    n = n + 1 - mod(n, 2)
    # Also this multiplier is probably not right for the Fourier expansion.
    m = mround(Int, m * 1.25 * pi * sqrt(2))
    m = m + mod(m, 2)

    # Create the tensor product grid
    r = chebpts(n)
    r = r[div(n + 1, 2):end] # r should be restricted to [0,1].
    tt, rr = _sa_meshgrid(trigpts(m, [-pi, pi]), r)

    # Sample the random function over the square and create the diskfun.
    F = feval(fsquare, rr .* cos.(tt), rr .* sin.(tt))
    return diskfun(F)
end
