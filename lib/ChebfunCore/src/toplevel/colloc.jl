# Numeric static methods of the collocation discretizations that the
# top-level functions (diffmat, cumsummat, jacpts, ultrapts, ...) need:
#   @chebcolloc/baryDiffMat.m, chebcolloc1.diffmat, chebcolloc1.cumsummat,
#   chebcolloc2.diffmat, chebcolloc2.cumsummat, @trigcolloc/diffmat.m,
#   @trigcolloc/cumsummat.m.
# (The chebop component may wrap these as methods of its discretization
# types.)

"""
    D = chebcolloc_baryDiffMat(x, w=baryWeights(x), k=1, t=nothing)

Port of @chebcolloc/baryDiffMat.m: barycentric differentiation matrix of order
`k` for nodes `x` with barycentric weights `w` (`t` = acos(x), optional, for
more accurate differences).
"""
function chebcolloc_baryDiffMat(x::AbstractVector, w = nothing, k::Integer = 1, t = nothing)
    N = length(x)
    if N == 0
        return zeros(0, 0)
    elseif N == 1
        return zeros(1, 1)
    end
    if k == 0
        return eye(N)
    end
    if w === nothing
        w = baryWeights(x)
    end
    w = vec(w)
    if length(x) != length(w)
        cheb_error("CHEBFUN:COLLOC:baryDiffMat:xwlengths", "length(x) must equal length(w).")
    end
    if t !== nothing
        tt = reverse(vec(t)) ./ 2
        Dx = [2 * sin(tt[i] + tt[j]) * sin(tt[i] - tt[j]) for i in 1:N, j in 1:N]
    else
        Dx = [x[i] - x[j] for i in 1:N, j in 1:N]       # All pairwise differences.
    end
    # Flipping trick: Dx(idxTo) = -DxRot(idxTo) on the part below the
    # anti-diagonal (i + j > N + 1).
    DxRot = rot180(Dx)
    for j in 1:N, i in 1:N
        if i + j > N + 1
            Dx[i, j] = -DxRot[i, j]
        end
    end
    for i in 1:N
        Dx[i, i] = 1                                      # Add identity.
    end
    Dxi = 1 ./ Dx                                         # Reciprocal.
    Dw = [w[j] / w[i] for i in 1:N, j in 1:N]             # Pairwise divisions.
    for i in 1:N
        Dw[i, i] = 0                                      # Subtract identity.
    end
    D = Dw .* Dxi
    _negsumtrick!(D)
    h = div(N, 2)
    for kk in 1:h
        D[N+1-kk, N+1-kk] = -D[kk, kk]
    end
    if k == 1
        return D
    end
    # Second order:
    dg = diag(D)
    D = 2 .* D .* (dg .- Dxi)
    _negsumtrick!(D)
    # Higher orders:
    for n in 3:k
        dg = diag(D)
        D = n .* Dxi .* (Dw .* dg .- D)
        _negsumtrick!(D)
    end
    return D
end

# Fuse the angular differences and barycentric ratios for the first derivative.
# Entries below the anti-diagonal use the reflected difference but their own
# weight ratio, preserving the operation order of the general recurrence.
function _chebcolloc_first_derivative(w::Vector{Float64}, t::Vector{Float64})
    n = length(w)
    n <= 1 && return zeros(n, n)
    tt = reverse(t) ./ 2
    D = Matrix{Float64}(undef, n, n)
    @inbounds for j in 1:n
        for i in 1:n+1-j
            reciprocal = 1 / (2 * sin(tt[i] + tt[j]) * sin(tt[i] - tt[j]))
            if i != j
                D[i, j] = (w[j] / w[i]) * reciprocal
                if i + j < n + 1
                    ir, jr = n + 1 - i, n + 1 - j
                    D[ir, jr] = (w[jr] / w[ir]) * (-reciprocal)
                end
            end
        end
    end
    _negsumtrick!(D)
    @inbounds for i in 1:fld(n, 2)
        D[n+1-i, n+1-i] = -D[i, i]
    end
    return D
end

# D(ii) = 0; D(ii) = -sum(D, 2)
function _negsumtrick!(D::AbstractMatrix)
    N = size(D, 1)
    for i in 1:N
        D[i, i] = 0
    end
    s = sum(D; dims = 2)
    for i in 1:N
        D[i, i] = -s[i]
    end
    return D
end

"""MATLAB `rot90(A, 2)`."""
rot180(A::AbstractMatrix) = A[end:-1:1, end:-1:1]

"""Port of chebcolloc1.diffmat(N, k): differentiation matrix on 1st-kind points."""
function chebcolloc1_diffmat(N::Integer, k::Integer = 1)
    return _chebcolloc_diffmat(ChebTech1, N, k)
end

"""Port of chebcolloc2.diffmat(N, k): differentiation matrix on 2nd-kind points."""
function chebcolloc2_diffmat(N::Integer, k::Integer = 1)
    return _chebcolloc_diffmat(ChebTech2, N, k)
end

function _chebcolloc_diffmat(::Type{T}, N::Integer, k::Integer) where {T<:ChebTech}
    w = barywts(T, N)
    t = angles(T, N)
    if k == 1 && w isa Vector{Float64} && t isa Vector{Float64}
        return _chebcolloc_first_derivative(w, t)
    end
    return chebcolloc_baryDiffMat(chebpts(T, N), w, k, t)
end

"""
    differentiation_matrix(grid::ChebyshevGrid, n; order=1)

Dense collocation differentiation matrix on the given Chebyshev grid.
"""
function differentiation_matrix(grid::ChebyshevGrid{K,R}, n::Integer; order::Integer = 1) where {K,R}
    n = _point_grids_count(n)
    order >= 0 || throw(DomainError(order, "expected a nonnegative derivative order"))
    D = K == 1 ? chebcolloc1_diffmat(n, order) : chebcolloc2_diffmat(n, order)
    a, b = grid.interval
    result = convert(Matrix{R}, D::Matrix{Float64})::Matrix{R}
    result .*= (2 / (b - a))^order
    return result
end

const _CHEBCOLLOC1_CUMSUMMAT_CACHE = Dict{Int,Matrix{Float64}}()
const _CHEBCOLLOC2_CUMSUMMAT_CACHE = Dict{Int,Matrix{Float64}}()

# Matrix mapping coeffs -> integral coeffs (highest order term truncated).
function _colloc_cumsum_B(N::Integer)
    B = zeros(N + 1, N + 1)
    for k in 1:N
        B[k+1, k] = 1 / (2k)
        k2 = k == 1 ? 1 : 2 * (k - 1)
        B[k, k+1] = -1 / k2
    end
    v = ones(N)
    v[2:2:end] .= -1
    B[1, :] = vec(sum(Diagonal(v) * B[2:N+1, :]; dims = 1))
    B[:, 1] = 2 .* B[:, 1]
    return B
end

"""Port of chebcolloc2.cumsummat(N): integration matrix on 2nd-kind points."""
function chebcolloc2_cumsummat(N::Integer)
    N = N - 1
    if N == 0
        return ones(1, 1)
    end
    haskey(_CHEBCOLLOC2_CUMSUMMAT_CACHE, N) && return copy(_CHEBCOLLOC2_CUMSUMMAT_CACHE[N])
    T = coeffs2vals(ChebTech2, eye(N + 1))
    Tinv = vals2coeffs(ChebTech2, eye(N + 1))
    B = _colloc_cumsum_B(N)
    Q = T * B * Tinv
    Q[1, :] .= 0           # Make exact.
    _CHEBCOLLOC2_CUMSUMMAT_CACHE[N] = Q
    return copy(Q)
end

"""Port of chebcolloc1.cumsummat(N): integration matrix on 1st-kind points."""
function chebcolloc1_cumsummat(N::Integer)
    N = N - 1
    if N == 0
        # (MATLAB indexes CACHE{0} here and errors.)
        cheb_error("MATLAB:badsubscript", "Index in position 1 is invalid.")
    end
    haskey(_CHEBCOLLOC1_CUMSUMMAT_CACHE, N) && return copy(_CHEBCOLLOC1_CUMSUMMAT_CACHE[N])
    T = coeffs2vals(ChebTech1, eye(N + 1))
    Tinv = vals2coeffs(ChebTech1, eye(N + 1))
    B = _colloc_cumsum_B(N)
    Q = T * B * Tinv
    _CHEBCOLLOC1_CUMSUMMAT_CACHE[N] = Q
    return copy(Q)
end

"""Port of @trigcolloc/diffmat.m: Fourier differentiation matrix of order `m`
on `N` equispaced points in [-1, 1)."""
function trigcolloc_diffmat(N::Integer, m::Integer = 1)
    if N == 0
        return zeros(0, 0)
    end
    if N == 1
        return zeros(1, 1)
    end
    h = 2 * pi / N
    kk = collect(1:N-1)
    if m == 0
        return eye(N)
    elseif m == 1
        if isodd(N)
            column = [0.0; 0.5 .* csc.(kk .* h ./ 2)]
        else
            column = [0.0; 0.5 .* cot.(kk .* h ./ 2)]
        end
        column[2:2:end] .= -column[2:2:end]
        row = column[[1; N:-1:2]]
        D = toeplitz(column, row)
    elseif m == 2
        if isodd(N)
            tmp = csc.(kk .* h ./ 2) .* cot.(kk .* h ./ 2)
            column = [pi^2 / 3 / h^2 - 1 / 12; 0.5 .* tmp]
        else
            column = [pi^2 / 3 / h^2 + 1 / 6; 0.5 .* csc.(kk .* h ./ 2) .^ 2]
        end
        column[1:2:end] .= -column[1:2:end]
        D = toeplitz(column)
    elseif N isa Int && m isa Int
        # Keep higher-order formulas out of the first inference of orders 1 and 2.
        return Base.inferencebarrier(_trigcolloc_diffmat_highorder)(N, m, h, kk)::Matrix{Float64}
    else
        return _trigcolloc_diffmat_highorder(N, m, h, kk)
    end
    return pi^m .* D
end

function _trigcolloc_diffmat_highorder(N, m, h, kk)
    if m == 3
        if isodd(N)
            cscc = csc.(kk .* h ./ 2)
            cott = cot.(kk .* h ./ 2)
            column = [0.0; 3 / 8 .* cscc .* cott .^ 2 .+ 3 / 8 .* cscc .^ 3 .- pi^2 / 2 / h^2 .* cscc]
        else
            tmp = csc.(kk .* h ./ 2) .^ 2 .* cot.(kk .* h ./ 2)
            column = [0.0; 3 / 4 .* tmp .- pi^2 / 2 / h^2 .* cot.(kk .* h ./ 2)]
        end
        column[2:2:end] .= -column[2:2:end]
        row = column[[1; N:-1:2]]
        D = toeplitz(column, row)
    elseif m == 4
        cscc = csc.(kk .* h ./ 2)
        cott = cot.(kk .* h ./ 2)
        if isodd(N)
            column = [-pi^4 / 5 / h^4 + pi^2 / 6 / h^2 - 7 / 240;
                5 / 4 .* cscc .^ 3 .* cott .+ 1 / 4 .* cscc .* cott .^ 3 .-
                (pi^2 / h^2) .* cscc .* cott]
        else
            column = [-pi^4 / 5 / h^4 - pi^2 / 3 / h^2 + 1 / 30;
                cscc .^ 2 .* cott .^ 2 .+ 0.5 .* cscc .^ 4 .-
                (pi^2 / h^2) .* cscc .^ 2]
        end
        column[1:2:end] .= -column[1:2:end]
        D = toeplitz(column)
    else
        if isodd(N)
            kv = [collect(0:div(N - 1, 2)); collect(-div(N - 1, 2):-1)]
        else
            kv = [collect(0:div(N, 2)-1); 0; collect(-div(N, 2)+1:-1)]
        end
        column = (im .* kv) .^ m
        D = real(mifft(column .* mfft(eye(N))))
    end
    return pi^m .* D
end

"""Port of @trigcolloc/cumsummat.m (not supported: throws)."""
function trigcolloc_cumsummat(N::Integer)
    cheb_error("CHEBFUN:TRIGCOLLOC:cumsummat:notSupported",
               "Indefinite integration is currently not supported for " *
               "TRIGCOLLOC discretization.\nPlease consider using " *
               "CHEBCOLLOC2 or ULTRAS discretization.")
end
