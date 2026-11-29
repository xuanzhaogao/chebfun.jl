# Ports of padeapprox.m, VAorthog.m, VAeval.m, abstractQR.m, seedRNG.m and
# the numeric kernels of trigdouble.m.

"""
    r = padeapprox(f, m, n, tol=1e-14, rad=1, N=2048)
    r, a, b, mu, nu, poles, residues = padeapprox(f, m, n, ...; nargout=7)

Port of padeapprox.m (Gonnet, Guettel & Trefethen robust Pade
approximation): the type (m, n) Pade approximant `r` (a function) to the
Taylor coefficients `f` (a vector) or to the function `f` (its Taylor
coefficients are computed by FFT on the circle of radius `rad` with `N`
points).  `a`, `b` are the numerator/denominator coefficients (ascending),
`mu`, `nu` the exact degrees; poles and residues are computed only when
`nargout > 5`.  Use `nothing` for a default argument.
"""
function padeapprox(f, m::Integer, n::Integer, tol = nothing, r = nothing, N = nothing; nargout::Int = 1)
    if tol === nothing || (tol isa AbstractArray && isempty(tol))
        tol = 1e-14
    end
    if !(f isa Number || f isa AbstractArray{<:Number})
        if r === nothing || (r isa AbstractArray && isempty(r))
            r = 1
        end
        if N === nothing || (N isa AbstractArray && isempty(N))
            N = 2048
        end
        z = r .* exp.(2im * pi .* collect(0:N-1) ./ N)
        fz = map(f, z)
        fc = fft(complex(fz)) ./ N
        tc = 1e-15 * norm(fc)
        fc[abs.(fc).<tc] .= 0
        fv = norm(imag.(fc), Inf) < tc ? real.(fc) : fc
        f = fv ./ r .^ collect(0:(N-1))
    end
    fvec = f isa Number ? [f] : vec(f)
    T = promote_type(eltype(fvec), Float64)
    c = [Vector{T}(fvec); zeros(T, max(m + n + 1 - length(fvec), 0))]
    c = c[1:m+n+1]
    ts = tol * norm(c)
    local a, b, mu, nu
    if norm(c[1:m+1], Inf) <= tol * norm(c, Inf)    # Special case r = 0.
        a = T[0]
        b = T[1]
        mu = -Inf
        nu = 0
    else                                            # General case.
        row = [c[1]; zeros(T, n)]
        col = c
        local Z, C
        while true
            if n == 0
                a = c[1:m+1]
                b = T[1]
                break
            end
            Z = toeplitz(col[1:m+n+1], row[1:n+1])
            C = Z[m+2:m+n+1, :]
            rho = sum(svdvals(C) .> ts)
            if rho == n
                break
            end
            m = m - (n - rho)
            n = rho
        end
        if n > 0
            F = svd(C; full = true)
            b = F.V[:, n+1]
            D = Diagonal(abs.(b) .+ sqrt(eps()))
            QR = qr(Matrix((C * D)'))
            Q = QR.Q * Matrix{eltype(QR.factors)}(I, n + 1, n + 1)
            b = D * Q[:, n+1]
            b = b ./ norm(b)
            a = Z[1:m+1, 1:n+1] * b
            lam = findfirst(>(tol), abs.(b)) - 1
            b = b[lam+1:end]
            a = a[lam+1:end]
            b = b[1:findlast(>(tol), abs.(b))]
        end
        la = findlast(>(ts), abs.(a))
        a = a[1:(la === nothing ? 0 : la)]
        a = a ./ b[1]
        b = b ./ b[1]
        mu = length(a) - 1
        nu = length(b) - 1
    end
    a = narrowreal(a)
    b = narrowreal(b)
    rfun = z -> polyval(a[end:-1:1], z) ./ polyval(b[end:-1:1], z)
    if nargout > 5
        poles = _polyroots(b[end:-1:1])
        t = max(tol, 1e-7)    # Perturbation for residue estimate.
        residues = t .* (rfun(poles .+ t) .- rfun(poles .- t)) ./ 2
        return (rfun, a, b, mu, nu, poles, residues)[1:min(nargout, 7)]
    end
    nargout <= 1 && return rfun
    return (rfun, a, b, mu, nu)[1:nargout]
end

# MATLAB roots(c): roots of the polynomial with coefficients c (descending).
function _polyroots(c::AbstractVector)
    c = collect(c)
    n = length(c)
    inz = findall(!=(0), c)
    if isempty(inz)
        return zeros(eltype(float(c)), 0)
    end
    c = c[inz[1]:inz[end]]
    r = zeros(complex(float(eltype(c))), n - inz[end])
    d = c[2:end] ./ c[1]
    while any(isinf, d)
        c = c[2:end]
        d = c[2:end] ./ c[1]
    end
    n = length(c)
    if n > 1
        a = diagm(-1 => ones(eltype(d), n - 2))
        a = Matrix{eltype(d)}(a)
        a[1, :] = -d
        r = [r; eigvals(a)]
    end
    return narrowreal(r)
end

"""
    Hes, R = VAorthog(Z, n, Pol=nothing)

Port of VAorthog.m: Vandermonde-with-Arnoldi orthogonalization of the
polynomial basis of degree `n` (plus, optionally, rational bases with the
poles in each vector of the collection `Pol`) on the sample points `Z`.
`Hes` is a Vector of Hessenberg matrices.
"""
function VAorthog(Z::AbstractVector, n::Integer, Pol = nothing)
    M = length(Z)
    T = promote_type(eltype(Z), Float64)
    # First orthogonalize the polynomial part:
    Q = ones(T, M, 1)
    H = zeros(T, n + 1, n)
    for k in 1:n
        q = Z .* Q[:, k]
        for j in 1:k
            H[j, k] = dot(Q[:, j], q) / M
            q = q .- H[j, k] .* Q[:, j]
        end
        H[k+1, k] = norm(q) / sqrt(M)
        Q = [Q q ./ H[k+1, k]]
    end
    Hes = Any[H]
    R = Q
    # Next orthogonalize the pole parts, if any:
    if Pol !== nothing
        for pol in Pol
            np = length(pol)
            H = zeros(promote_type(T, eltype(pol)), np, np - 1)
            Q = ones(promote_type(T, eltype(pol)), M, 1)
            for k in 1:np
                q = Q[:, k] ./ (Z .- pol[k])
                if k + 1 > size(H, 1)
                    H = [H; zeros(eltype(H), k + 1 - size(H, 1), size(H, 2))]
                end
                if k > size(H, 2)
                    H = [H zeros(eltype(H), size(H, 1), k - size(H, 2))]
                end
                for j in 1:k
                    H[j, k] = dot(Q[:, j], q) / M
                    q = q .- H[j, k] .* Q[:, j]
                end
                H[k+1, k] = norm(q) / sqrt(M)
                Q = [Q q ./ H[k+1, k]]
            end
            push!(Hes, H)
            R = [R Q[:, 2:end]]
        end
    end
    return Hes, R
end

"""
    R0, R1 = VAeval(Z, Hes, Pol=nothing)

Port of VAeval.m: evaluate the Vandermonde-with-Arnoldi basis (`R0`) and its
derivative (`R1`) at the points `Z`, given the Hessenberg matrices `Hes`
from `VAorthog`.
"""
function VAeval(Z::AbstractVector, Hes, Pol = nothing)
    M = length(Z)
    Hs = collect(Hes)
    H = Hs[1]
    n = size(H, 2)
    T = promote_type(eltype(Z), eltype(H), Float64)
    Q = ones(T, M, 1)
    D = zeros(T, M, 1)
    for k in 1:n
        hkk = H[k+1, k]
        qn = (Z .* Q[:, k] .- Q[:, 1:k] * H[1:k, k]) ./ hkk
        dn = (Z .* D[:, k] .- D[:, 1:k] * H[1:k, k] .+ Q[:, k]) ./ hkk
        Q = [Q qn]
        D = [D dn]
    end
    R0 = Q
    R1 = D
    # Next construct the pole parts of the basis, if any:
    if Pol !== nothing
        for (ip, pol) in enumerate(Pol)
            H = Hs[ip+1]
            np = length(pol)
            T2 = promote_type(T, eltype(H), eltype(pol))
            Q = ones(T2, M, 1)
            D = zeros(T2, M, 1)
            for k in 1:np
                Zpki = 1 ./ (Z .- pol[k])
                hkk = H[k+1, k]
                qn = (Q[:, k] .* Zpki .- Q[:, 1:k] * H[1:k, k]) ./ hkk
                dn = (D[:, k] .* Zpki .- D[:, 1:k] * H[1:k, k] .- Q[:, k] .* Zpki .^ 2) ./ hkk
                Q = [Q qn]
                D = [D dn]
            end
            R0 = [R0 Q[:, 2:end]]
            R1 = [R1 D[:, 2:end]]
        end
    end
    return R0, R1
end

"""
    Q, R = abstractQR(A, E, myInnerProduct, myNorm=norm, tol=eps)

Port of abstractQR.m: Householder QR factorization of the columns of `A`
with respect to an abstract inner product, using the orthonormal "target"
columns `E` (Trefethen, "Householder triangularization of a quasimatrix").
This port works on numeric matrices (columns `A[:, k]`).
"""
function abstractQR(A::AbstractMatrix, E::AbstractMatrix, myInnerProduct, myNorm = norm, tol = eps())
    numCols = size(A, 2)
    TA = promote_type(eltype(A), eltype(E), Float64)
    A = Matrix{TA}(A)
    E = Matrix{TA}(E)
    R = zeros(TA, numCols, numCols)
    V = copy(A)                  # cols of V will store Householder vectors
    for k in 1:numCols
        # Indices:
        Iv = 1:k-1
        J = k+1:numCols
        # Scale:
        scl = max(myNorm(E[:, k]), myNorm(A[:, k]))
        # Multiply the kth column of E by a sign so that it is "in the same
        # direction" as the kth column of A:
        ex = myInnerProduct(E[:, k], A[:, k])
        aex = abs(ex)
        if aex < tol * scl
            s = 1
        else
            s = -sign(ex / aex)
        end
        E[:, k] = E[:, k] .* s
        # Compute the norm of the kth column of A:
        r = sqrt(myInnerProduct(A[:, k], A[:, k]))
        R[k, k] = r
        # Compute the reflection v:
        v = r .* E[:, k] .- A[:, k]
        # Make it more orthogonal:
        for i in Iv
            ev = myInnerProduct(E[:, i], v)
            v = v .- E[:, i] .* ev
        end
        # Normalize:
        nv = sqrt(myInnerProduct(v, v))
        if real(nv) < tol * scl   # MATLAB < compares real parts
            v = E[:, k]
        else
            v = v ./ nv
        end
        # Store:
        V[:, k] = v
        # Subtract v from the remaining columns of A:
        for j in J
            # Apply the Householder reflection:
            av = myInnerProduct(v, A[:, j])
            A[:, j] = A[:, j] .- 2 .* v .* av
            # Compute other nonzero entries in the current row and store them:
            rr = myInnerProduct(E[:, k], A[:, j])
            R[k, j] = rr
            # Subtract off projections onto the current vector E(:,k):
            A[:, j] = A[:, j] .- E[:, k] .* rr
        end
    end
    # Form a matrix Q from the Householder vectors V:
    Q = E
    for k in numCols:-1:1
        for j in k:numCols
            vq = myInnerProduct(V[:, k], Q[:, j])
            Q[:, j] = Q[:, j] .- 2 .* (V[:, k] .* vq)
        end
    end
    return Q, R
end

"""
    seedRNG(s)

Port of seedRNG.m: seed the random number generator (`Random.seed!(s)`).
(Julia's random streams differ from MATLAB's.)
"""
seedRNG(s::Integer) = (Random.seed!(s); nothing)

# ---------------------------------------------------------------- trigdouble
# trigdouble.m is a subclass of chebdouble (chebop component); its numeric
# kernels are provided here for that component:

"""Port of trigdouble/diff: k-th derivative of the values `u` on `dom`."""
function trigdouble_diff(values::AbstractVecOrMat, dom, k::Integer = 1)
    N = size(values, 1)
    D = trigcolloc_diffmat(N, k)
    c = 2 / (dom[end] - dom[1])
    return c^k .* (D * values)
end

"""Port of trigdouble/sum: integral of the values `u` on `dom` (trapezoid rule)."""
function trigdouble_sum(values::AbstractVecOrMat, dom)
    N = size(values, 1)
    c = (dom[end] - dom[1]) / 2    # Interval scaling.
    W = c .* quadwts(TrigTech, N)
    return transpose(W) * values
end

"""Port of trigdouble/feval: evaluate the values `u` on `dom` at `y`."""
function trigdouble_feval(values::AbstractVecOrMat, dom, y)
    n = size(values, 1)
    x = trigpts(n, dom)
    return trigBary(y, values, x, dom)
end
