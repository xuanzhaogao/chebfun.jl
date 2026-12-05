# FastTransforms computes the same grid without materializing the full
# tensor product. The generic paduapts method owns the degree-zero case.
function paduapts(n::Int, dom = [-1.0, 1.0, -1.0, 1.0]; nargout::Int = 1)
    if n <= 0 || !isassigned(_basis_backend)
        return invoke(paduapts, Tuple{Integer,Any}, n, dom; nargout)
    end
    interval = floatvec(dom)
    xy = _basis_backend[].paduapoints(n)::Matrix{Float64}
    if isodd(n)
        xy = _paduapts_restore_order(xy, n)
    end
    for j in 1:2
        a, b = interval[2j-1], interval[2j]
        (a == -1 && b == 1) && continue
        @inbounds for i in axes(xy, 1)
            t = xy[i, j]
            xy[i, j] = b * (t + 1) / 2 + a * (1 - t) / 2
        end
    end
    nargout <= 1 && return xy
    idx = BitMatrix([isodd(i+j) for i in 1:n+2, j in 1:n+1])
    return xy, idx
end

function _paduapts_restore_order(source, n)
    # Odd-degree FastTransforms grids reflect the first coordinate. Reverse
    # the groups along that axis, retaining the order within each group.
    xy = similar(source)
    top = size(source, 1)
    offset = 0
    for j in 0:n
        count = (n+1) ÷ 2 + isodd(j)
        @inbounds for k in 1:count
            xy[offset+k, 1] = -source[top-count+k, 1]
            xy[offset+k, 2] = source[top-count+k, 2]
        end
        offset += count
        top -= count
    end
    return xy
end
