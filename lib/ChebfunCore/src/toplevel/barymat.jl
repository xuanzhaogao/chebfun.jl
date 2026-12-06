# Port of barymat.m and baryWeights.m.

"""
    B = barymat(y, x, w=nothing, s=nothing, r=nothing, doFlip=false)

Port of barymat.m: the barycentric interpolation matrix `B` (length(y) x
length(x)) mapping values at the nodes `x` (with barycentric weights `w`,
default: Chebyshev 2nd-kind weights) to values at `y`.  If the angles `s`
(of `x`) and `r` (of `y`) are given, the differences are computed with the
more accurate trigonometric formula; `doFlip = true` enforces symmetry.
"""
function barymat(y, x, w = nothing, s = nothing, r = nothing, doFlip::Bool = false)
    yv = y isa Number ? [float(y)] : y
    xv = x isa Number ? [float(x)] : x
    if isempty(yv) || isempty(xv)
        return zeros(0, 0)
    end
    if (xv isa AbstractMatrix && size(xv, 2) > 1) || (yv isa AbstractMatrix && size(yv, 2) > 1)
        cheb_error("CHEBFUN:barymat:dims", "Inputs should be column vectors.")
    end
    xv = vec(xv)
    yv = vec(yv)
    N = length(xv)
    M = length(yv)

    # Nodes and evaluation points are equal:
    if M == N && all(xv .== yv)
        return eye(Int(N))
    end

    # Default to the Chebyshev barycentric weights:
    if w === nothing || isempty(w)
        wv = ones(N)
        wv[2:2:end] .= -1
        wv[1] = 0.5 * wv[1]
        wv[N] = 0.5 * wv[N]
    else
        wv = vec(w)
    end

    if r === nothing
        # Repmat(Y-X'):
        B = [yv[j] - xv[k] for j in 1:M, k in 1:N]
    else
        # Use the more accurate formula:
        rv = r isa Number ? [r] : vec(r)
        sv = s isa Number ? [s] : vec(s)
        # 2*bsxfun(@(r, s) sin((s+r)/2).* sin((r-s)/2), r.', s): the
        # (j, k) entry uses s(j) (column) and r(k) (row).
        B = [2 * sin((sv[j] + rv[k]) / 2) * sin((rv[k] - sv[j]) / 2) for j in 1:length(sv), k in 1:length(rv)]
    end

    T = promote_type(eltype(B), eltype(wv))
    B = Matrix{T}(B)
    if M >= 500 && N >= 1000      # <-- Experimentally determined.
        B = transpose(wv) ./ B             # w(k)/(y(j)-x(k))
        B = B ./ sum(B; dims = 2)          # Normalisation.
    else
        # Construct B column by column for efficiency.
        for k in 1:N
            B[:, k] = wv[k] ./ B[:, k]     # w(k)/(y(j)-x(k))
        end
        c = 1 ./ sum(B; dims = 2)          # Normalisation.
        for j in 1:M
            B[j, :] = B[j, :] .* c[j]
        end
    end

    # Where points coincide there will be division by zeros (as above).
    # Replace these entries with the identity:
    B[isnan.(B)] .= 1

    # Flipping trick:
    if doFlip
        ii = _barymat_flipidx(M, N)
        rot90D = rot180(B)
        B[ii] = rot90D[ii]
        B[isnan.(B)] .= 1
    end
    return B
end

# ii = logical(rot90(tril(ones(M, N)), 2)); ii = fliplr(ii);
function _barymat_flipidx(M, N)
    L = [i >= j for i in 1:M, j in 1:N]   # tril(ones(M, N))
    R = rot180(L)
    return reverse(R; dims = 2)
end

"""
    w = baryWeights(x)

Port of baryWeights.m: barycentric weights for the (real or complex) points
`x`, scaled to have infinity norm 1.  Returns a column Vector.
"""
function baryWeights(x::AbstractVecOrMat)
    n, m = size(x, 1), size(x, 2)
    if m > 1
        if n > 1
            cheb_error("CHEBFUN:baryWeights:matrix", "Input must be a vector.")
        else
            n = m
        end
    end
    x = vec(x)
    if isreal(x)
        xr = real.(x)
        C = 4 / (maximum(xr) - minimum(xr))   # Capacity of interval.
    else
        C = 1   # Scaling by capacity doesn't apply for complex nodes.
    end
    if n < 2001     # For small n using matrices is faster.
        V = [C * (x[i] - x[j]) for i in 1:n, j in 1:n]
        for i in 1:n
            V[i, i] = 1
        end
        # (MATLAB: exp(sum(log(abs(V)))) with MATLAB's exp/log (openlibm:
        # mexp/mlog) and MATLAB's column-sum order (_msumcols).)
        VV = mexp(vec(_msumcols(mlog(abs.(V)))))
        w = 1 ./ (vec(prod(sign.(V); dims = 1)) .* VV)
    else            # For large n use a loop.
        w = ones(eltype(float(x)), n)
        for j in 1:n
            v = C .* (x[j] .- x)
            v[j] = 1
            vv = mexp(_msum(mlog(abs.(v))))
            w[j] = 1 / (prod(sign.(v)) * vv)
        end
    end
    return w ./ norm(w, Inf)
end
