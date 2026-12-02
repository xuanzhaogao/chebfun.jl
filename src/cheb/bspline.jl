# Port of +cheb/bspline.m.

"""
    B = cheb.bspline(m)

Return a ChebMatrix containing the first `m` B-splines, starting with the
constant 1 on `[-1/2, 1/2]`. Each successive spline is smoother by one
derivative and its support extends by 1/2 in each direction. Access the
individual splines as `B[k]`.
"""
function bspline(m::Real)
    s = chebfun(1, [-0.5, 0.5])
    B = chebmatrix(s)
    # MATLAB grows the row of blocks through linear indexing.
    B.blocks = Matrix{Any}(undef, 1, max(1, floor(Int, m)))
    B.blocks[1] = s
    for k in 1:size(B.blocks, 2)-1
        B.blocks[k+1] = conv(B[k], s)
    end
    return B
end
