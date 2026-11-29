# MATLAB built-in polynomial helpers needed by the chebfun calculus group
# (@chebfun/residue.m calls MATLAB's numeric RESIDUE).  Included from
# src/chebfun/include_calculus.jl.
#
# Clean-room implementation (DESIGN.md section 9): written from the
# documented behaviour of MATLAB's ROOTS / POLY / CONV / DECONV / RESIDUE
# (partial fraction expansion; poles from ROOTS, direct term by polynomial
# long division, poles equal within a relative tolerance of 1e-3 treated as
# one repeated pole, poles listed by decreasing magnitude), not from MATLAB
# source code.  Outputs were checked against MATLAB R2025a.

# Roots of the polynomial with coefficients c (descending powers): eigenvalues
# of the companion matrix (as documented for MATLAB ROOTS), plus the zero
# roots from trailing zero coefficients.
function _calcx_polyroots(c::AbstractVector)
    nzidx = findall(!iszero, c)
    isempty(nzidx) && return Float64[]
    first_nz, last_nz = nzidx[1], nzidx[end]
    nzero = length(c) - last_nz
    core = float.(collect(c[first_nz:last_nz]))
    deg = length(core) - 1
    rts = ComplexF64[]
    if deg >= 1
        C = zeros(eltype(core), deg, deg)
        for j in 1:deg
            C[1, j] = -core[j+1] / core[1]
        end
        for i in 2:deg
            C[i, i-1] = 1
        end
        rts = ComplexF64.(eigvals(C))
    end
    return narrowreal(vcat(rts, zeros(ComplexF64, nzero)))
end

# Monic polynomial (descending powers) with the given roots.
function _calcx_fromroots(rts::AbstractVector)
    c = ComplexF64[1.0]
    for z in rts
        c = vcat(c, 0) .- z .* vcat(0, c)
    end
    # Roots closed under conjugation give a real polynomial.
    if all(z -> any(w -> w == conj(z), rts), rts)
        return real.(c)
    end
    return narrowreal(c)
end

# Product of two polynomials (coefficient convolution).
function _calcx_polymul(a::AbstractVector, b::AbstractVector)
    (isempty(a) || isempty(b)) && return promote_type(eltype(a), eltype(b))[]
    out = zeros(promote_type(eltype(a), eltype(b)), length(a) + length(b) - 1)
    for (i, ai) in enumerate(a), (j, bj) in enumerate(b)
        out[i+j-1] += ai * bj
    end
    return out
end

# Polynomial long division: num = den * quo + rem (rem has the length of num).
function _calcx_polydiv(num::AbstractVector, den::AbstractVector)
    T = promote_type(eltype(num), eltype(den), Float64)
    rem = Vector{T}(num)
    nq = length(num) - length(den) + 1
    nq <= 0 && return T[], rem
    quo = zeros(T, nq)
    for i in 1:nq
        quo[i] = rem[i] / den[1]
        for j in eachindex(den)
            rem[i+j-1] -= quo[i] * den[j]
        end
    end
    return quo, rem
end

# Group poles that agree within a relative tolerance into repeated poles.
# Returns a vector of (pole, multiplicity, member indices); clusters are
# ordered by decreasing magnitude when `bymag` is true, otherwise by first
# appearance.
function _calcx_groupPoles(p::AbstractVector, tol::Real, bymag::Bool)
    order = bymag ? sortperm(abs.(p); rev = true, alg = MergeSort) : collect(eachindex(p))
    unused = trues(length(p))
    groups = Tuple{eltype(p),Int,Vector{Int}}[]
    for i in order
        unused[i] || continue
        lead = p[i]
        thr = all(!iszero, p[unused]) ? tol * abs(lead) : tol
        members = [j for j in order if unused[j] && abs(p[j] - lead) < thr]
        for j in members
            unused[j] = false
        end
        push!(groups, (lead, length(members), members))
    end
    return groups
end

# Taylor coefficients of the polynomial c (descending powers) around z0,
# t[k+1] = c^(k)(z0)/k!, k = 0..N-1 (synthetic division).
function _calcx_taylor(c::AbstractVector, z0, N::Integer)
    work = collect(promote_type(eltype(c), typeof(z0)), c)
    t = zeros(eltype(work), N)
    for k in 1:N
        isempty(work) && break
        acc = zero(eltype(work))
        nxt = similar(work, max(length(work) - 1, 0))
        for (i, ci) in enumerate(work)
            acc = acc * z0 + ci
            i < length(work) && (nxt[i] = acc)
        end
        t[k] = acc
        work = nxt
    end
    return t
end

"""
    r, p, k = residue(b::AbstractVector, a::AbstractVector)
    b, a = residue(r, p, k)

Partial fraction expansion (MATLAB RESIDUE): `b(s)/a(s) = sum_j r_j/(s -
p_j)^m_j + k(s)` for coefficient vectors in descending powers, where a pole
repeated `m` times appears `m` times in `p` with the coefficients of
`1/(s-p)`, `1/(s-p)^2`, ... in that order.  With three arguments, converts an
expansion back to the numerator `b` and denominator `a`.
"""
function residue(b::AbstractVector{<:Number}, a::AbstractVector{<:Number})
    reltol = 1e-3
    # Drop leading zeros and make the denominator monic:
    b = float.(collect(b))
    a = float.(collect(a))
    ib = findfirst(!iszero, b)
    b = ib === nothing ? b : b[ib:end]
    ia = findfirst(!iszero, a)
    a = a[ia:end]
    b = b ./ a[1]
    a = a ./ a[1]
    # Direct term by long division (only for an improper fraction):
    k = eltype(b)[]
    if length(b) >= length(a)
        k, b = _calcx_polydiv(b, a)
    end
    rts = _calcx_polyroots(a)
    isempty(rts) && return zeros(0), zeros(0), k
    groups = _calcx_groupPoles(rts, reltol, true)
    # A cluster of nearby roots is represented by its mean.
    centers = [sum(rts[g[3]]) / g[2] for g in groups]
    mults = [g[2] for g in groups]
    poles = reduce(vcat, [fill(centers[i], mults[i]) for i in eachindex(groups)])
    res = zeros(promote_type(eltype(b), eltype(poles)), length(poles))
    pos = 0
    for i in eachindex(groups)
        z, m = centers[i], mults[i]
        # q = a / (s - z)^m, written with the other (averaged) poles:
        others = reduce(vcat, [fill(centers[j], mults[j]) for j in eachindex(groups) if j != i];
                        init = eltype(centers)[])
        q = _calcx_fromroots(others)
        # Coefficients of the Laurent expansion of b/a at z: Taylor series of
        # b/q around z divided by (s - z)^m.
        tb = _calcx_taylor(b, z, m)
        tq = _calcx_taylor(q, z, m)
        h = zeros(promote_type(eltype(tb), eltype(tq)), m)
        for n in 1:m
            s = tb[n]
            for j in 1:n-1
                s -= h[j] * tq[n-j+1]
            end
            h[n] = s / tq[1]
        end
        # h[n] multiplies (s-z)^(n-1-m): residue of 1/(s-z)^l is h[m-l+1].
        for l in 1:m
            res[pos+l] = h[m-l+1]
        end
        pos += m
    end
    return narrowreal(res), narrowreal(poles), narrowreal(k)
end

function residue(r::AbstractVector{<:Number}, p::AbstractVector{<:Number},
                 k::Union{Number,AbstractVector{<:Number}})
    reltol = 1e-3
    groups = _calcx_groupPoles(collect(p), reltol, false)
    den = _calcx_fromroots(collect(p))
    n = length(p)
    num = zeros(promote_type(eltype(r), eltype(den), Float64), n)
    for g in groups
        members = g[3]
        # The l-th member of a repeated pole carries 1/(s - p)^l:
        for (l, idx) in enumerate(members)
            # den / (s - p_idx)^l = product of all other factors:
            rest = collect(p)
            removed = 0
            for j in members
                removed == l && break
                deleteat!(rest, findfirst(==(p[j]), rest))
                removed += 1
            end
            term = _calcx_fromroots(rest)
            term = [zeros(eltype(term), n - length(term)); term]
            num = num .+ r[idx] .* term
        end
    end
    kv = k isa Number ? [k] : collect(k)
    if !isempty(kv) && any(!iszero, kv)
        num = [zeros(eltype(num), length(kv)); num] .+ _calcx_polymul(kv, den)
    end
    return narrowreal(num), narrowreal(den)
end
