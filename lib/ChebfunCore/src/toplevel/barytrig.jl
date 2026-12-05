# Ports of reval.m, revaltrig.m, prz.m, prztrig.m, diffbarytrig.m,
# trigBary.m, trigBaryWeights.m.

"""
    r = reval(zz, zj, fj, wj)

Port of reval.m: evaluate the rational function in barycentric form with
support points `zj`, values `fj` and weights `wj` at `zz` (same shape).
"""
function reval(zz, zj::AbstractVector, fj::AbstractVector, wj::AbstractVector)
    zv = zz isa Number ? [zz] : vec(zz)
    CC = 1 ./ (zv .- transpose(zj))                  # Cauchy matrix
    r = (CC * (wj .* fj)) ./ (CC * wj)               # vector of values
    T = promote_type(eltype(r), eltype(fj), eltype(wj))
    r = Vector{T}(r)
    r[isinf.(zv)] .= sum(wj .* fj) / sum(wj)
    ii = findall(isnan, r)                           # Find values NaN = Inf/Inf if any.
    for jj in eachindex(ii)
        k = ii[jj]
        if isnan(zv[k]) || !any(zv[k] .== zj)
            # r(NaN) = NaN is fine; the NaN is not at a support point.
        else
            r[k] = fj[findfirst(==(zv[k]), zj)]      # Set to the corresponding value.
        end
    end
    zz isa Number && return r[1]
    return reshape(r, size(zz))
end

"""
    r = revaltrig(zz, zj, fj, wj, form)

Port of revaltrig.m: evaluate the trigonometric rational function in
barycentric form (`form = "even"` (cot) or `"odd"` (csc)) at `zz`.
"""
function revaltrig(zz, zj::AbstractVector, fj::AbstractVector, wj::AbstractVector, form)
    form = String(form)
    zv = zz isa Number ? [zz] : vec(zz)
    cst = form == "even" ? cot : csc
    # (MATLAB's cot/csc return NaN at real +-Inf; Julia's throw DomainError.)
    cstm(t) = (t isa Real && isinf(t)) ? NaN : cst(t)
    CC = cstm.((zv .- transpose(zj)) ./ 2)           # Cauchy matrix
    r = (CC * (wj .* fj)) ./ (CC * wj)               # vector of values
    T = promote_type(eltype(r), eltype(fj), eltype(wj), ComplexF64)
    r = Vector{T}(r)
    # Deal with input inf: (real(zv/1i) is imag(zv))
    yv = real.(zv ./ im)
    if form == "odd"
        r[isinf.(yv) .& (yv .> 0)] .= sum(wj .* fj .* exp.(-im .* zj ./ 2)) / sum(wj .* exp.(-im .* zj ./ 2))
        r[isinf.(yv) .& (yv .< 0)] .= sum(wj .* fj .* exp.(im .* zj ./ 2)) / sum(wj .* exp.(im .* zj ./ 2))
    elseif form == "even"
        r[isinf.(yv)] .= sum(wj .* fj) / sum(wj)
    end
    # Deal with NaN:
    ii = findall(isnan, r)
    for jj in eachindex(ii)
        k = ii[jj]
        if isnan(zv[k]) || !any(zv[k] .== zj)
        else
            r[k] = fj[findfirst(==(zv[k]), zj)]
        end
    end
    r = narrowreal(r)
    zz isa Number && return r[1]
    return reshape(r, size(zz))
end

"""
    pol, res, zer = prz(zj, fj, wj)

Port of prz.m: poles, residues and zeros of the rational function in
barycentric form (generalized eigenvalue problems).
"""
function prz(zj::AbstractVector, fj::AbstractVector, wj::AbstractVector)
    keep = wj .!= 0          # remove zero weights to avoid spurious poles
    wj = wj[keep]
    fj = fj[keep]
    zj = zj[keep]
    m = length(wj)
    # Compute poles via generalized eigenvalue problem:
    B = eye(m + 1)
    B[1, 1] = 0
    E = [0 transpose(wj); ones(m) diagm(zj)]
    pol = _meigvals(E, B)
    pol = pol[.!isinf.(pol)]
    # Compute residues via formula for res of quotient of analytic functions:
    N(t) = (1 ./ (t .- transpose(zj))) * (fj .* wj)
    Ddiff(t) = -((1 ./ (t .- transpose(zj))) .^ 2) * wj
    res = N(pol) ./ Ddiff(pol)
    # Compute zeros via generalized eigenvalue problem:
    E = [0 transpose(wj .* fj); ones(m) diagm(zj)]
    zer = _meigvals(E, B)
    zer = zer[.!isinf.(zer)]
    return pol, res, zer
end

"""
    pol, res, zer = prztrig(zj, fj, wj, form)

Port of prztrig.m: poles, residues and zeros of a trigonometric rational
function in barycentric form (`form = "even"` or `"odd"`).
"""
function prztrig(zj::AbstractVector, fj::AbstractVector, wj::AbstractVector, form)
    form = String(form)
    m = length(wj)
    if form == "even"   # Even (cot) approximant
        d = zj .!= pi          # Special case with support point at half of period
        zjp = tan.(zj[d] ./ 2)   # Coordinate transformation.
        wjp = wj[d] .* (1 .+ zjp .^ 2)
        if mtrue(abs.(zjp) .> 1e5)
            cheb_warn("", "The transformation for finding the poles and zeros may be ill-conditioned.")
        end
        B = eye(m + 1)
        B[1, 1] = 0
        cd = sum(zjp .* wj[d])    # Constant term due to transformation
        if all(d)                 # When none of the support points are pi
            Ep = [cd transpose(wjp); ones(m) diagm(zjp)]
        else                      # When one of the support points is pi
            Ep = [-wj[.!d] cd transpose(wjp);
                1 zeros(1, m);
                zeros(m - 1) ones(m - 1) diagm(zjp)]
            Ep[2, 2] = 0
        end
        polp = _meigvals(Ep, B)
        polp = polp[.!isinf.(polp)]      # Remove spurious pole(s)
        pol = 2 .* atan.(complex.(polp)) # Invert transformation
        cn = sum(fj[d] .* zjp .* wj[d])  # Constant term due to transformation
        if all(d)
            Ez = [cn transpose(fj[d]) .* transpose(wjp); ones(m) diagm(zjp)]
        else
            Ez = [-fj[.!d][1] * wj[.!d][1] cn transpose(fj[d]) .* transpose(wjp);
                1 zeros(1, m);
                zeros(m - 1) ones(m - 1) diagm(zjp)]
            Ez[2, 2] = 0
        end
        zerp = _meigvals(Ez, B)
        zerp = zerp[.!isinf.(zerp)]      # Remove spurious zero(s)
        zer = 2 .* atan.(complex.(zerp)) # Reverse transformation
        zer = Vector{ComplexF64}(zer)
        pol = Vector{ComplexF64}(pol)
        zer[abs.(zerp .- im) .< 1e-10] .= complex(0.0, Inf)
        zer[abs.(zerp .+ im) .< 1e-10] .= complex(0.0, -Inf)
        pol[abs.(polp .- im) .< 1e-10] .= complex(0.0, Inf)
        pol[abs.(polp .+ im) .< 1e-10] .= complex(0.0, -Inf)
    else                 # Odd (csc) approximant
        zjp = exp.(im .* zj)               # Coordinate transformation.
        wjp = wj .* exp.(im .* zj ./ 2)
        B = eye(m + 1)
        B[1, 1] = 0
        Ep = [0 transpose(wjp); ones(m) diagm(zjp)]
        polp = _meigvals(Ep, B)
        polp = polp[.!isinf.(polp)]        # Remove spurious pole(s)
        pol = -im .* log.(complex.(polp))  # Invert transformation
        Ez = [0 transpose(fj) .* transpose(wjp); ones(m) diagm(zjp)]
        zerp = _meigvals(Ez, B)
        zerp = zerp[.!isinf.(zerp)]        # Remove spurious zero(s)
        zer = -im .* log.(complex.(zerp))  # Reverse transformation
        zer = Vector{ComplexF64}(zer)
        pol = Vector{ComplexF64}(pol)
        zer[abs.(zerp) .< 1e-10] .= complex(0.0, Inf)
        zer[abs.(zerp) .> 1e10] .= complex(0.0, -Inf)
        pol[abs.(polp) .< 1e-10] .= complex(0.0, Inf)
        pol[abs.(polp) .> 1e10] .= complex(0.0, -Inf)
    end
    # Remove coincident poles and zeros at +1i*Inf / -1i*Inf:
    for target in (complex(0.0, Inf), complex(0.0, -Inf))
        zerI = findall(==(target), zer)
        polI = findall(==(target), pol)
        numI = min(length(zerI), length(polI))
        deleteat!(zer, zerI[1:numI])
        deleteat!(pol, polI[1:numI])
    end
    # Project poles and zeros onto the strip [0, 2*pi):
    pol = _prztrig_project_period.(pol)
    zer = _prztrig_project_period.(zer)
    # Compute residues:
    if !isempty(pol)
        if form == "even"
            Nf = t -> cot.((t .- transpose(zj)) ./ 2) * (fj .* wj)
            Ddiff = t -> (-1 / 2 .* csc.((t .- transpose(zj)) ./ 2) .^ 2) * wj
        else
            Nf = t -> csc.((t .- transpose(zj)) ./ 2) * (fj .* wj)
            Ddiff = t -> (-1 / 2 .* csc.((t .- transpose(zj)) ./ 2) .* cot.((t .- transpose(zj)) ./ 2)) * wj
        end
        res = Nf(pol) ./ Ddiff(pol)
    else
        res = ComplexF64[]
    end
    return pol, res, zer
end

function _prztrig_project_period(z)
    period = 2 * pi
    projected = z - period * floor(real(z / period))
    # An eigenvalue at the period boundary can round one ulp below 2π.
    # Use the same endpoint as when the period addition rounds up to 2π.
    return real(projected) == prevfloat(period) ? complex(period, imag(projected)) : projected
end

"""
    d = diffbarytrig(zz, zj, fj, wj, form="odd", N=1)

Port of diffbarytrig.m: the `N`-th derivative at `zz` of the trigonometric
rational function in barycentric form (`form = "even"` or `"odd"`; extra
arguments may be given in any order, as in MATLAB).
"""
function diffbarytrig(zz, zj::AbstractVector, fj::AbstractVector, wj::AbstractVector, varargin...)
    form = "odd"   # Default value for form
    N = 1          # Default value for derivative
    for v in varargin
        if v isa Union{AbstractString,Symbol} && startswith(lowercase(String(v)), "even")
            form = "even"
        elseif v isa Union{AbstractString,Symbol} && startswith(lowercase(String(v)), "odd")
            form = "odd"
        elseif v isa Real
            N = Int(v)
            if N == 0
                cheb_error("Use revaltrig.m for function evaluation")
            end
        end
    end
    m = length(zj)
    zv = zz isa Number ? [zz] : vec(zz)
    npts = length(zv)
    zvp = zv .- 2 * pi .* floor.(real.(zv ./ (2 * pi)))   # Project onto first period window
    cst = form == "even" ? cot : csc
    T = promote_type(eltype(zvp), eltype(zj), eltype(fj), eltype(wj), Float64)
    CC = cst.((zvp .- transpose(zj)) ./ 2)                 # Cauchy matrix
    rpDen = CC * wj                                         # Denominator of derivative
    rn = (CC * (wj .* fj)) ./ (CC * wj)                     # vector of values
    rp = zeros(promote_type(T, eltype(rn)), npts, N + 1)
    D = zeros(promote_type(T, eltype(rn)), m, m, N + 1)
    D[:, :, 1] = eye(m)
    rp[:, 1] = rn
    binom(p, q) = Float64(factorial(p)) / (Float64(factorial(q)) * Float64(factorial(p - q)))
    for p in 1:N
        # Derivatives at the evaluation points:
        tz = (zvp .- transpose(zj)) ./ 2
        dc = _dbt_diffCst(tz, collect(p:-1:1), form)     # orders p - q, q = 0..p-1
        acc = zeros(eltype(rp), npts)
        # rp(:,p+1) = sum(sum(DR,2),3)./rpDen
        S2 = zeros(eltype(rp), npts, p)
        for q in 0:p-1
            hv = q == 0 ? 1.0 : 0.0                     # heaviside(.5 - q)
            DRq = binom(p, q) * 2.0^(q - p) .* dc[:, :, q+1] .*
                  (hv .* transpose(fj) .- rp[:, q+1]) .* transpose(wj)
            S2[:, q+1] = sum(DRq; dims = 2)
        end
        rp[:, p+1] = vec(sum(S2; dims = 2)) ./ rpDen
        # Derivatives at the support points:
        qs = collect(1:p)
        ci0 = _dbt_diffCstInv(zeros(m, 1), qs, form)    # m x 1 x p
        ciZ = _dbt_diffCstInv((zj .- transpose(zj)) ./ 2, qs, form)   # m x m x p
        Ssum = zeros(eltype(D), m, m)
        Wr = [wj[j] / wj[i] for i in 1:m, j in 1:m]      # wj.'./wj
        for s in 1:p
            Dsl = D[:, :, p+1-s]                          # D(:,:,flip(1:p))
            firstSum = Wr .* diag(Dsl) .* 2.0^(-s) .* ci0[:, 1, s]
            secondSum = Dsl .* 2.0^(-s) .* ciZ[:, :, s]
            Ssum = Ssum .+ binom(p, s) .* (firstSum .- secondSum)
        end
        D1 = cst.((zj .- transpose(zj)) ./ 2) .* Ssum
        for i in 1:m
            D1[i, i] = 0
        end
        rs = sum(D1; dims = 2)
        for i in 1:m
            D1[i, i] = D1[i, i] - rs[i]
        end
        D[:, :, p+1] = D1
    end
    # Remove NaNs at support points:
    ii = findall(isnan, rp[:, N+1])
    DZJ = D[:, :, end] * fj     # derivative at zj
    for jj in eachindex(ii)
        k = ii[jj]
        if isnan(zvp[k]) || !any(zvp[k] .== zj)
        else
            rp[k, N+1] = DZJ[findfirst(==(zvp[k]), zj)]
        end
    end
    rp[isinf.(real.(zvp ./ im)), N+1] .= 0
    d = narrowreal(rp[:, N+1])
    zz isa Number && return d[1]
    return reshape(d, size(zz))
end

# n-th derivatives of cot at t (an array), for the orders in `ns`; returns an
# array of size (size(t)..., length(ns)).
function _dbt_diffCot(t::AbstractMatrix, ns::AbstractVector)
    x = tan.(t .+ pi / 2)
    nmax = maximum(ns)
    P = zeros(eltype(x), size(x, 1), size(x, 2), nmax + 1)
    P[:, :, 1] = -x
    for k in 0:(nmax-1)
        acc = zeros(eltype(x), size(x))
        for l in 0:k
            acc = acc .+ Float64(factorial(k)) / (Float64(factorial(l)) * Float64(factorial(k - l))) .*
                         P[:, :, l+1] .* P[:, :, 1+k-l]
        end
        P[:, :, k+2] = -acc .- (k == 0 ? 1.0 : 0.0)      # heaviside(eps - k)
    end
    return P[:, :, ns.+1]
end

function _dbt_diffCsc(t, ns)
    a = _dbt_diffCot(t ./ 2, ns)
    b = _dbt_diffCot(t, ns)
    return reshape(0.5 .^ ns, 1, 1, :) .* a .- b
end
_dbt_diffSin(t, ns) = sin.(t .+ reshape(ns, 1, 1, :) .* pi ./ 2)
_dbt_diffTan(t, ns) = -_dbt_diffCot(t .- pi / 2, ns)
_dbt_diffCstInv(t, ns, form) = form == "even" ? _dbt_diffTan(t, ns) : _dbt_diffSin(t, ns)
_dbt_diffCst(t, ns, form) = form == "even" ? _dbt_diffCot(t, ns) : _dbt_diffCsc(t, ns)

"""
    fx = trigBary(x, fvals, xk=trigpts(n, [-pi,pi]), dom=[-pi,pi])

Port of trigBary.m: trigonometric barycentric interpolation of the values
`fvals` (n x m) at the nodes `xk` in `dom`, evaluated at `x`.
"""
function trigBary(x, fvals::AbstractVecOrMat, xk = nothing, dom = nothing)
    F = fvals isa AbstractVector ? reshape(fvals, :, 1) : fvals
    n, m = size(F)
    scalarx = x isa Number
    xa = scalarx ? [x] : x
    sizex = size(xa)
    ndimsx = max(ndims(xa), 2)
    if m > 1 && ndimsx > 2
        cheb_error("CHEBFUN:trigBary:evalArrayAtNDArray",
                   "TRIGBARY does not support evaluation of vectors of polynomials at " *
                   "inputs with more than two dimensions.")
    end
    if xk !== nothing && xk isa AbstractMatrix && min(size(xk)...) > 1
        cheb_error("CHEBFUN:trigBary:xVector", "xk must be a vector.")
    end
    if dom === nothing
        dom = [-pi, pi]
    end
    if xk === nothing
        # (MATLAB calls trigtech.trigpts(n, [-pi, pi]).)
        xk = trigpts(n, [-pi, pi])
    end
    a = dom[1]
    b = dom[2]
    # Map the input and output to [-pi, pi]:
    xk = pi / (b - a) .* (2 .* vec(xk) .- a .- b)
    xv = pi / (b - a) .* (2 .* vec(xa) .- a .- b)
    xkMax = maximum(xk)
    xkMin = minimum(xk)
    if xkMax > pi + 10 * eps() || xkMin < -pi - 10 * eps()
        cheb_error("CHEBFUN:trigbary:invalidNodes", "nodes XK must lie within the domain")
    end
    F = Matrix(F)
    if norm([xk[1], xk[end]] .- [-pi, pi]) < 2 * pi * eps()
        xk = xk[1:end-1]
        F[1, :] = (F[1, :] .+ F[end, :]) ./ 2
        F = F[1:end-1, :]
    end
    vk = trigBaryWeights(xk)
    # Return empty for empty x:
    if isempty(xv)
        return scalarx ? x : copy(xa)
    end
    if n == 1
        fx = repeat(F, length(xv), 1)
        return _trigbary_out(fx, m, scalarx, sizex, ndimsx, xa)
    end
    if mtrue(many(isnan.(F)))
        fx = fill(NaN, length(xv), m)
        return _trigbary_out(fx, m, scalarx, sizex, ndimsx, xa)
    end
    if rem(n, 2) == 0
        s = sum(xk)
        if abs(rem(s, pi)) < 4 * pi * eps()
            c = 0.0
        else
            c = cot(s / 2)
        end
        ctsc = z -> cot(z) + c
    else
        ctsc = z -> csc(z)
    end
    Tn = promote_type(eltype(xv), eltype(F), Float64)
    num = zeros(Tn, length(xv), m)
    denom = zeros(Tn, length(xv), m)
    for j in eachindex(xk)
        tmp = vk[j] .* ctsc.((xv .- xk[j]) ./ 2)
        num = num .+ tmp .* transpose(F[j, :])
        denom = denom .+ tmp
    end
    fx = num ./ denom
    for k in findall(isnan, fx[:, 1])
        index = findfirst(==(xv[k]), xk)
        if index !== nothing
            fx[k, :] = F[index, :]
        end
    end
    return _trigbary_out(fx, m, scalarx, sizex, ndimsx, xa)
end

function _trigbary_out(fx, m, scalarx, sizex, ndimsx, xa)
    if m == 1
        scalarx && return fx[1, 1]
        return xa isa AbstractVector ? vec(fx) : reshape(fx, sizex)
    end
    if ndimsx == 2 && length(sizex) == 2 && sizex[2] > 1
        return reshape(fx, sizex[1], div(m * length(xa), sizex[1]))
    end
    return fx
end

"""
    w = trigBaryWeights(x)

Port of trigBaryWeights.m: barycentric weights for trigonometric
interpolation at the points `x` in [-pi, pi), scaled to infinity norm 1.
"""
function trigBaryWeights(x::AbstractVecOrMat)
    n, m = size(x, 1), size(x, 2)
    if m > 1
        if n > 1
            cheb_error("CHEBFUN:trigBaryWts:matrix", "Input must be a vector.")
        else
            n = m
        end
    end
    x = vec(x)
    # Equispaced points:
    if all(abs.(diff(x) .- 2 * pi / n) .< maximum(abs.(x)) * eps())
        w = ones(length(x))
        w[2:2:end] .= -1
        return w
    end
    if n < 2001     # For small n using matrices is faster.
        V = [sin(0.5 * (x[i] - x[j])) for i in 1:n, j in 1:n]
        for i in 1:n
            V[i, i] = 1
        end
        VV = exp.(vec(sum(log.(abs.(V)); dims = 1)))
        w = 1 ./ (vec(prod(sign.(V); dims = 1)) .* VV)
    else            # For large n use a loop.
        w = ones(eltype(float(x)), n)
        for j in 1:n
            v = sin.(0.5 .* (x[j] .- x))
            v[j] = 1
            vv = exp(sum(log.(abs.(v))))
            w[j] = 1 / (prod(sign.(v)) * vv)
        end
    end
    return w ./ norm(w, Inf)
end

"""
    _meigvals(A, B)

MATLAB `eig(A, B)` for a general (nonsymmetric) pencil: LAPACK xGGEV3
eigenvalues alpha./beta, where beta == 0 gives Inf (NaN if also alpha == 0),
as in MATLAB.  (Julia's complex division by zero would give NaN.)
"""
function _meigvals(A::AbstractMatrix, B::AbstractMatrix)
    T = promote_type(eltype(A), eltype(B), Float64)
    if T <: Real
        alphar, alphai, beta, _, _ = LAPACK.ggev3!('N', 'N', Matrix{T}(A), Matrix{T}(B))
        if all(iszero, alphai)
            return [beta[k] == 0 ? (alphar[k] == 0 ? NaN : Inf) : alphar[k] / beta[k] for k in eachindex(beta)]
        end
        return [beta[k] == 0 ? (alphar[k] == 0 && alphai[k] == 0 ? complex(NaN, NaN) : complex(Inf, NaN)) :
                complex(alphar[k], alphai[k]) / beta[k] for k in eachindex(beta)]
    else
        alpha, beta, _, _ = LAPACK.ggev3!('N', 'N', Matrix{T}(A), Matrix{T}(B))
        return [beta[k] == 0 ? (alpha[k] == 0 ? complex(NaN, NaN) : complex(Inf, NaN)) :
                alpha[k] / beta[k] for k in eachindex(beta)]
    end
end
