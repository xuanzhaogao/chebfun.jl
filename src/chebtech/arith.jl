# Basic arithmetic & calculus for @chebtech (ported from @chebtech/*.m).

"""Port of @chebtech/plus.m."""
function plus(f::ChebTech, g::ChebTech)
    (isempty(f) || isempty(g)) && return typeof(f)()
    f = copy(f)
    g = copy(g)
    nf = size(f.coeffs, 1)
    ng = size(g.coeffs, 1)
    if nf > ng
        g = prolong(g, nf)
    elseif nf < ng
        f = prolong(f, ng)
    end
    tol = eps() .* mmax(vscale(f), vscale(g))
    f.coeffs = f.coeffs .+ g.coeffs
    absCoeffs = abs.(f.coeffs)
    isz = absCoeffs .< 0.2 .* tol
    if all(isz)
        happy = f.ishappy && g.ishappy
        z = zeros(1, size(f.coeffs, 2))
        f = make(typeof(f), z, MStruct(vscale = z))
        f.ishappy = happy
    else
        f.ishappy = f.ishappy && g.ishappy
    end
    return f
end
function plus(f::ChebTech, g::Union{Number,AbstractVecOrMat{<:Number}})
    isempty(f) && return typeof(f)()
    f = copy(f)
    g = g isa Number ? g : rowmat(g)
    c = f.coeffs
    if size(g, 2) > 1 && size(c, 2) == 1
        c = repeat(c, 1, size(g, 2))
    end
    T = promote_type(eltype(c), eltype(g))
    c = Matrix{T}(c)
    c[1, :] = c[1:1, :] .+ g
    f.coeffs = c
    return f
end
plus(g::Union{Number,AbstractVecOrMat{<:Number}}, f::ChebTech) = plus(f, g)
+(f::ChebTech, g::ChebTech) = plus(f, g)
+(f::ChebTech, g::Number) = plus(f, g)
+(g::Number, f::ChebTech) = plus(f, g)
+(f::ChebTech) = f

"""Port of @chebtech/uminus.m."""
function uminus(f::ChebTech)
    f = copy(f)
    f.coeffs = -f.coeffs
    return f
end
-(f::ChebTech) = uminus(f)

"""Port of @chebtech/minus.m."""
minus(f::ChebTech, g::ChebTech) = plus(f, uminus(g))
minus(f::ChebTech, g) = plus(f, -g)
minus(g, f::ChebTech) = plus(uminus(f), g)
-(f::ChebTech, g::ChebTech) = minus(f, g)
-(f::ChebTech, g::Number) = minus(f, g)
-(g::Number, f::ChebTech) = minus(g, f)

"""Port of @chebtech/times.m."""
function times(f::ChebTech, g::Union{Number,AbstractVecOrMat{<:Number}})
    isempty(f) && return typeof(f)()
    f = copy(f)
    if g isa Number
        f.coeffs = f.coeffs .* g
    else
        g = rowmat(g)
        if size(g, 2) > 1
            f.coeffs = f.coeffs .* g
        else
            f.coeffs = f.coeffs .* g[1]
        end
    end
    if !any(x -> x != 0, f.coeffs)
        f.coeffs = 0 .* f.coeffs[1:1, :]
    end
    return f
end
times(g::Union{Number,AbstractVecOrMat{<:Number}}, f::ChebTech) = times(f, g)
function times(f::ChebTech, g::ChebTech)
    (isempty(f) || isempty(g)) && return typeof(f)()
    if size(f.coeffs, 1) == 1
        return times(g, f.coeffs)
    elseif size(g.coeffs, 1) == 1
        return times(f, g.coeffs)
    end
    f = copy(f)
    coeffs, pos = _coeff_times_main(f.coeffs, g.coeffs)
    f.coeffs = coeffs
    f.ishappy = f.ishappy && g.ishappy
    f = simplify(f)
    if pos
        values = abs.(coeffs2vals(typeof(f), f.coeffs))
        f.coeffs = vals2coeffs(typeof(f), values)
    end
    return f
end
*(f::ChebTech, g::ChebTech) = times(f, g)
*(f::ChebTech, g::Number) = times(f, g)
*(g::Number, f::ChebTech) = times(f, g)
/(f::ChebTech, g::Number) = times(f, 1 / g)

function _coeff_times_main(f::AbstractMatrix, g::AbstractMatrix)
    fn, fm = size(f)
    gn, gm = size(g)
    N = fn + gn - 1
    T = promote_type(eltype(f), eltype(g))
    F = zeros(T, N, fm); F[1:fn, :] = f
    G = zeros(T, N, gm); G[1:gn, :] = g
    if fm != gm
        if fm == 1
            F = repeat(F, 1, gm)
        elseif gm == 1
            G = repeat(G, 1, fm)
        else
            cheb_error("CHEBFUN:CHEBTECH:times:dim2", "Inner matrix dimensions must agree.")
        end
    end
    pos = false
    if mtrue(mall(F .== G))
        coeffs = _coeff_times(F, G)
        if isreal(F)
            pos = true
        end
    elseif mtrue(mall(conj.(F) .== G))
        coeffs = _coeff_times(conj.(F), G)
        pos = true
    else
        coeffs = _coeff_times(F, G)
    end
    return coeffs, pos
end

function _coeff_times(fc::AbstractMatrix, gc::AbstractMatrix)
    mn = size(fc, 1)
    t = [2 .* fc[1:1, :]; fc[2:end, :]]
    x = [2 .* gc[1:1, :]; gc[2:end, :]]
    xprime = fft(complex(float([x; x[end:-1:2, :]])), 1)
    aprime = fft(complex(float([t; t[end:-1:2, :]])), 1)
    Tfg = ifft(aprime .* xprime, 1)
    hc = 0.25 .* [Tfg[1:1, :]; Tfg[2:end, :] .+ Tfg[end:-1:2, :]]
    hc = hc[1:mn, :]
    if isreal(fc) && isreal(gc)
        hc = real.(hc)
    end
    return hc
end

"""Port of @chebtech/sum.m (definite integral over [-1,1]; 1 x m row)."""
function sum(f::ChebTech, dim::Integer = 1)
    if dim == 2
        f = copy(f)
        f.coeffs = sum(f.coeffs; dims = 2)
        return f
    end
    n = size(f.coeffs, 1)
    isempty(f) && return Float64[]
    n == 1 && return 2 .* f.coeffs
    c = copy(f.coeffs)
    c[2:2:end, :] .= 0
    w = [2.0 0.0 transpose(2.0 ./ (1 .- (2:n-1) .^ 2))]
    return w * c
end

"""Port of @chebtech/diff.m."""
function diff(f::ChebTech, k::Integer = 1, dim::Integer = 1)
    isempty(f) && return f
    k == 0 && return f
    if dim == 1
        c = f.coeffs
        n = size(c, 1)
        if k >= n
            return make(typeof(f), zeros(1, size(f, 2)))
        end
        for _ in 1:k
            c = _computeDerCoeffs(c)
            n -= 1
        end
        f = copy(f)
        f.coeffs = c
        return f
    else
        if k >= size(f, 2)
            return typeof(f)()
        end
        f = copy(f)
        f.coeffs = Base.diff(f.coeffs; dims = 2)  # k-th difference below
        for _ in 2:k
            f.coeffs = Base.diff(f.coeffs; dims = 2)
        end
        return f
    end
end

function _computeDerCoeffs(c::AbstractMatrix)
    n, m = size(c)
    cout = zeros(eltype(c), n - 1, m)
    w = repeat(2 .* (1:n-1), 1, m)
    v = w .* c[2:end, :]
    cout[n-1:-2:1, :] = cumsum(v[n-1:-2:1, :]; dims = 1)
    cout[n-2:-2:1, :] = cumsum(v[n-2:-2:1, :]; dims = 1)
    cout[1, :] .= 0.5 .* cout[1, :]
    return cout
end

"""Port of @chebtech/cumsum.m (indefinite integral with f(-1) = 0)."""
function cumsum(f::ChebTech, dim::Integer = 1)
    isempty(f) && return f
    f = copy(f)
    if dim != 1
        f.coeffs = cumsum(f.coeffs; dims = 2)
        return f
    end
    c = f.coeffs
    n, m = size(c)
    c = [c; zeros(eltype(c), 2, m)]
    b = zeros(eltype(c), n + 1, m)
    b[3:n+1, :] = (c[2:n, :] .- c[4:n+2, :]) ./ repeat(2 .* (2:n), 1, m)
    b[2, :] = c[1, :] .- c[3, :] ./ 2
    v = ones(1, n)
    v[2:2:end] .= -1
    b[1, :] = v * b[2:end, :]
    f.coeffs = b
    f = simplify(f)
    lv = lval(f)
    c2 = copy(f.coeffs)
    c2[1, :] = c2[1:1, :] .- lv
    f.coeffs = c2
    return f
end

"""Port of @chebtech/simplify.m."""
function simplify(f::ChebTech, tol = nothing)
    isempty(f) && return f
    f.ishappy || return f
    nold = length(f)
    N = max(17, Int(mround(nold * 1.25 + 5)))
    f = prolong(f, N)
    coeffs = f.coeffs
    n, m = size(coeffs)
    coeffs = vals2coeffs(ChebTech2, coeffs2vals(ChebTech2, coeffs))
    if tol === nothing
        tol = techPref(ChebTech2).chebfuneps
    end
    tol = rowmat(tol)
    if size(tol, 2) != m
        tol = maximum(tol) .* ones(1, m)
    end
    cutoff = 1
    for k in 1:m
        cutoff = max(cutoff, standardChop(coeffs[:, k], tol[k]))
    end
    cutoff = min(cutoff, nold)
    f = copy(f)
    f.coeffs = f.coeffs[1:cutoff, :]
    return f
end

"""
    compose(f, op, g=nothing, data=MStruct(), pref=nothing)

Port of @chebtech/compose.m: construct `op(f)` (or `op(f, g)`); if `op` is a
ChebTech, construct `op ∘ f`.
"""
function compose(f::ChebTech, op, g = nothing, data = MStruct(), pref = nothing)
    pref = pref === nothing ? techPref(f) : techPref(typeof(f), pref)
    nfuns = g === nothing ? 1 : 2
    pref.minSamples = max(pref.minSamples, length(f))
    pref.chebfuneps = max(eps(), pref.chebfuneps)
    pref.sampleTest = false
    if nfuns == 2
        pref.minSamples = max(pref.minSamples, length(g))
    elseif op isa ChebTech
        if size(op, 2) > 1 && size(f, 2) > 1
            cheb_error("CHEBFUN:CHEBTECH:compose:arrval",
                       "Cannot compose two array-valued CHEBTECH objects.")
        end
        pref.minSamples = max(pref.minSamples, length(op))
    end
    if pref.refinementFunction isa AbstractString
        if nfuns == 1
            newop = VecOp(x -> _applycompose(op, feval_mat(f, x)))
        else
            newop = VecOp(x -> _applycompose(op, feval_mat(f, x), feval_mat(g, x)))
        end
    else
        newop = op
    end
    return make(typeof(f), newop, data, pref)
end
_applycompose(op, V) = applyelem(op, V)
_applycompose(op::ChebTech, V) = _feval_shape(op, V)
_applycompose(op, V, W) = applyelem(op, V, W)
function _feval_shape(op::ChebTech, V::AbstractMatrix)
    if size(V, 2) == 1
        return feval_mat(op, vec(V))
    end
    return reshape(feval(op, vec(V)), size(V))
end

"""Evaluate at a vector of points, always returning a length(x) x m Matrix."""
function feval_mat(f, x::AbstractVector)
    y = feval(f, x)
    return y isa AbstractVector ? reshape(y, :, 1) : y
end

Base.isreal(f::ChebTech) = isreal(f.coeffs)
function Base.real(f::ChebTech)
    f = copy(f)
    f.coeffs = real.(f.coeffs)
    if all(iszero, f.coeffs)
        f.coeffs = zeros(1, size(f.coeffs, 2))
    end
    return f
end
function Base.imag(f::ChebTech)
    f = copy(f)
    f.coeffs = imag.(f.coeffs)
    if all(iszero, f.coeffs)
        f.coeffs = zeros(1, size(f.coeffs, 2))
    end
    return f
end
function Base.conj(f::ChebTech)
    f = copy(f)
    f.coeffs = conj.(f.coeffs)
    return f
end
Base.iszero(f::ChebTech) = all(iszero, f.coeffs)
