# Port of @chebfun3v: vector-valued functions with two or three chebfun3
# components.

"""
    F = chebfun3v(f, g, h)
    F = chebfun3v(f, g, h, [a, b, c, d, e, g])
    F = chebfun3v([f, g, h])          (MATLAB cell array {f, g, h})
    F = chebfun3v(f, g, h, "vectorize")

Construct a ChebFun3v (port of the MATLAB `chebfun3v` constructor).  The
components may be functions of three variables, chebfun3 objects or
numbers; two or three components are supported.  `chebfun3v()` is empty.
"""
function chebfun3v(varargin...)
    F = ChebFun3v()
    if isempty(varargin)
        return F
    end
    if varargin[1] isa ChebFun3v
        return varargin[1]
    end
    args = Any[varargin...]

    # Domain: (A numeric argument with 6 entries; or the domain of a chebfun3.)
    domain = [-1.0, 1.0, -1.0, 1.0, -1.0, 1.0]
    jj = 1
    while jj <= length(args)
        a = args[jj]
        if a isa AbstractArray{<:Number} && length(a) == 6
            domain = Float64.(vec(collect(a)))
            deleteat!(args, jj)
            continue
        elseif a isa ChebFun3
            domain = a.domain
        end
        jj += 1
    end

    # Vectorize flag?
    vectorize = false
    jj = 1
    while jj <= length(args)
        if _c3streq(args[jj], "vectorize")
            vectorize = true
            deleteat!(args, jj)
            continue
        end
        jj += 1
    end

    # Unwrap cell arrays (vectors of components):
    fh = Any[]
    for a in args
        if a isa AbstractVector && !(a isa AbstractVector{<:Number})
            append!(fh, a)
        else
            push!(fh, a)
        end
    end

    for jj in eachindex(fh)
        a = fh[jj]
        if a isa ChebFun3
            fh[jj] = a
        elseif _c3isdouble(a)
            fh[jj] = chebfun3(a, domain)
        else
            fh[jj] = vectorize ? chebfun3(a, domain, "vectorize") : chebfun3(a, domain)
        end
    end

    if length(fh) > 3
        cheb_error("CHEBFUN:CHEBFUN3V:arrayValued", "More than three components is not supported.")
    end
    if length(fh) == 0
        cheb_error("CHEBFUN:CHEBFUN3V:empty",
                   "The Chebfun3 constructor needs to be given function handles or chebfun3 objects.")
    end

    # Check domains of all the components agree:
    for jj in 2:length(fh)
        if !domainCheck(fh[1], fh[jj])
            cheb_error("CHEBFUN:CHEBFUN3V:domainCheck",
                       "All chebfun3 objects need to have the same domain.")
        end
    end
    return ChebFun3v(ChebFun3[f for f in fh], length(fh), false)
end

# ------------------------------------------------------------- queries ------
"""Port of @chebfun3v/isempty.m."""
Base.isempty(F::ChebFun3v) = isempty(F.components) || all(isempty, F.components)

"""Port of @chebfun3v/get.m: "components", "nComponents" or "isTransposed"."""
function get(f::ChebFun3v, propName::Union{AbstractString,Symbol})
    p = String(propName)
    p == "components" && return f.components
    p == "nComponents" && return f.nComponents
    p == "isTransposed" && return f.isTransposed
    cheb_error("CHEBFUN:CHEBFUN3V:get:propName", "$(p) is not a valid CHEBFUN3V property.")
end

"""Port of @chebfun3v/isPeriodicTech.m."""
isPeriodicTech(f::ChebFun3v) = all(isPeriodicTech(c) for c in f.components)

"""Port of @chebfun3v/isreal.m."""
Base.isreal(f::ChebFun3v) = isempty(f) ? true : all(isreal(c) for c in f.components)

"""
    size(F::ChebFun3v)       (K, Inf, Inf, Inf) for a column, (Inf, Inf, Inf, K) transposed
    size(F::ChebFun3v, dim)

Port of @chebfun3v/size.m.
"""
function Base.size(F::ChebFun3v)
    isempty(F) && return ()
    nF = F.nComponents
    return F.isTransposed ? (Inf, Inf, Inf, nF) : (nF, Inf, Inf, Inf)
end
function Base.size(F::ChebFun3v, dim::Integer)
    isempty(F) && return Float64[]
    s = size(F)
    if 1 <= dim <= 3
        return s[dim]
    end
    cheb_error("CHEBFUN:CHEBFUN3V:size:dim", "Unrecognised dimension.")
end

"""Port of @chebfun3v/vscale.m: the largest vscale of the components."""
vscale(F::ChebFun3v) = maximum(vscale(c) for c in F.components)

"""
    box = minandmax3est(F::ChebFun3v, N = 25)

Port of @chebfun3v/minandmax3est.m: `[min1, max1, min2, max2, ...]`.
"""
function minandmax3est(f::ChebFun3v, N = nothing)
    isempty(f) && return Float64[]
    box = Float64[]
    for c in f.components
        append!(box, minandmax3est(c, N))
    end
    return box
end

# ---------------------------------------------------------------- feval -----
"""
    vals = feval(F::ChebFun3v, x, y, z)     /  F(x, y, z)

Port of @chebfun3v/feval.m: an nComponents x length(x) matrix of values (a
vector for scalar points); slices `F(x, :, :)` give chebfun2v objects and
`F(:, y, z)` etc. a ChebFun with one column per component.
"""
function feval(F::ChebFun3v, x, y, z)
    isempty(F) && return Float64[]
    nF = F.nComponents
    isnum(a) = a isa Number || a isa AbstractArray{<:Number}
    iscol(a) = a isa Colon || (a isa Union{AbstractString,Symbol} && String(a) == ":")
    if isnum(x) && isnum(y) && isnum(z)
        if x isa Number
            return [feval(c, x, y, z) for c in F.components]
        end
        vals = reduce(vcat, [reshape(vec(feval(c, x, y, z)), 1, :) for c in F.components])
        return vals
    elseif (isnum(x) && iscol(y) && iscol(z)) || (iscol(x) && isnum(y) && iscol(z)) ||
           (iscol(x) && iscol(y) && isnum(z))
        comps = [feval(c, x, y, z) for c in F.components]
        vals = chebfun2v(comps...)
        vals.isTransposed = F.isTransposed
        return vals
    elseif (isnum(x) && isnum(y) && iscol(z)) || (isnum(x) && iscol(y) && isnum(z)) ||
           (iscol(x) && isnum(y) && isnum(z))
        cols = [feval(c, x, y, z) for c in F.components]
        return hcat(cols...)
    end
    cheb_error("CHEBFUN:CHEBFUN3V:feval:inputs", "Unrecognized inputs.")
end

"""
    subsref(F::ChebFun3v, "()", x, y, z)   (F(x, y, z))
    subsref(F::ChebFun3v, "()", k)         (F(k): the k-th component)

Port of @chebfun3v/subsref.m.
"""
function subsref(F::ChebFun3v, typ::AbstractString, idx...)
    isempty(F) && return Float64[]
    if typ == "."
        return get(F, idx[1])
    elseif typ == "()"
        if length(idx) > 1
            x, y, z = idx
            okarg(a) = a isa Number || a isa AbstractArray{<:Number} || a isa Colon ||
                       (a isa Union{AbstractString,Symbol} && String(a) == ":")
            if okarg(x) && okarg(y) && okarg(z)
                return feval(F, x, y, z)
            elseif x isa ChebFun && y isa ChebFun && z isa ChebFun
                return compose(hcat(x, y, z), F)
            elseif _c3isa(x, :ChebFun2) && _c3isa(y, :ChebFun2) && _c3isa(z, :ChebFun2)
                return compose(vcat(x, y, z), F)
            elseif x isa ChebFun3 && y isa ChebFun3 && z isa ChebFun3
                return compose(vcat(x, y, z), F)
            end
            cheb_error("CHEBFUN:CHEBFUN3V:subsref:inputs", "Unrecognized inputs.")
        elseif idx[1] isa ChebFun || idx[1] isa ChebFun3v || _c3isa(idx[1], :ChebFun2v) ||
               _c3isa(idx[1], :SphereFunv)
            return compose(idx[1], F)
        elseif idx[1] isa Number || idx[1] isa AbstractArray{<:Number}
            k = idx[1]
            if all(k .== 1)
                return F.components[1]
            elseif all(k .== 2)
                return F.components[2]
            elseif all(k .== 3) && length(F.components) >= 3
                return F.components[3]
            end
            cheb_error("CHEBFUN:CHEBFUN3V:subsref:index", "CHEBFUN3V only contains two/three components")
        end
    end
    cheb_error("CHEBFUN:CHEBFUN3V:subsref:unexpectedType", "Unexpected index type $(typ)")
end
(F::ChebFun3v)(x, y, z) = subsref(F, "()", x, y, z)
(F::ChebFun3v)(k) = subsref(F, "()", k)
Base.getindex(F::ChebFun3v, k::Integer) = subsref(F, "()", k)

# -------------------------------------------------------------- display -----
function Base.show(io::IO, F::ChebFun3v)
    if isempty(F)
        print(io, "empty chebfun3v")
        return
    end
    tString = F.isTransposed ? "Row vector" : "Column vector"
    println(io, "   chebfun3v object ($(tString)) containing:")
    for j in 1:F.nComponents
        println(io)
        show(io, F.components[j])
        j < F.nComponents && println(io)
    end
end
Base.show(io::IO, ::MIME"text/plain", F::ChebFun3v) = show(io, F)
disp(F::ChebFun3v) = (show(stdout, F); println())

# -------------------------------------------------------- concatenation -----
"""Port of @chebfun3v/horzcat.m (not supported)."""
Base.hcat(F::ChebFun3v, rest...) = cheb_error("CHEBFUN:CHEBFUN3V:horzcat:notSupported",
    "Horizontal concatenation of CHEBFUN3V objects is not supported.")

"""
    vcat(F::ChebFun3v, g)     ([F; g])

Port of @chebfun3v/vertcat.m: append a chebfun3 (or a number) to a ChebFun3v.
"""
Base.vcat(F::ChebFun3v, G::Union{ChebFun3,ChebFun3v,Number}) = _c3v_vertcat(F, G)
Base.vcat(F::Number, G::ChebFun3v) = _c3v_vertcat(F, G)
function _c3v_vertcat(F, G)
    if (F isa ChebFun3v && isempty(F)) || (G isa Union{ChebFun3,ChebFun3v} && isempty(G))
        return ChebFun3v()
    end
    if G isa Number
        Fc = F.components
        dom = Fc[1].domain
        G = chebfun3(G, Fc[1].domain)
    elseif F isa Number
        Gc = G.components
        dom = Gc[1].domain
        F = chebfun3(F, Gc[1].domain)
    elseif G isa ChebFun3
        if !domainCheck(F.components[1], G)
            cheb_error("CHEBFUN:CHEBFUN3V:vertcat:domain", "Inconsistent domains.")
        end
        dom = G.domain
    else
        cheb_error("CHEBFUN:CHEBFUN3V:vertcat:notSupported",
                   "Vertical concatenation of these objects is not supported.")
    end
    if F isa ChebFun3v
        op = [F.components; G]
    else
        op = [F; G.components]
    end
    return chebfun3v(op, dom)
end
vertcat(F::ChebFun3v, G) = vcat(F, G)

# --------------------------------------------------------- transposes -------
"""Port of @chebfun3v/transpose.m."""
function Base.transpose(F::ChebFun3v)
    F = copy(F)
    F.isTransposed = !F.isTransposed
    return F
end
"""Port of @chebfun3v/ctranspose.m."""
Base.adjoint(F::ChebFun3v) = conj(transpose(F))

# ------------------------------------------------------------ arithmetic ----
for (fn, bf) in ((:conj, :conj), (:real, :real), (:imag, :imag))
    @eval function Base.$fn(F::ChebFun3v)
        isempty(F) && return F
        F = copy(F)
        F.components = [$bf(c) for c in F.components]
        return F
    end
end
"""Port of @chebfun3v/uminus.m."""
function uminus(F::ChebFun3v)
    isempty(F) && return F
    F = copy(F)
    F.components = [uminus(c) for c in F.components]
    return F
end
"""Port of @chebfun3v/uplus.m."""
uplus(F::ChebFun3v) = F

"""
    plus(F, G)     (F + G)

Port of @chebfun3v/plus.m: componentwise sum with a ChebFun3v, a chebfun3, a
scalar or a vector.
"""
function plus(F::ChebFun3v, G)
    if isempty(F) || (G isa Union{ChebFun3,ChebFun3v,AbstractArray} && isempty(G))
        return ChebFun3v()
    end
    nF = F.nComponents
    F = copy(F)
    if G isa Union{Number,AbstractArray{<:Number}}
        if length(G) == 1
            F.components = [plus(c, first(G)) for c in F.components]
        elseif length(G) == nF
            F.components = [plus(F.components[jj], G[jj]) for jj in 1:nF]
        else
            cheb_error("CHEBFUN:CHEBFUN3V:plus:doubleSize", "Dimension mismatch.")
        end
    elseif G isa ChebFun3
        F.components = [plus(c, G) for c in F.components]
    elseif G isa ChebFun3v
        nG = G.nComponents
        if nG != nF
            cheb_error("CHEBFUN:CHEBFUN3V:plus:components",
                       "The chebfun3v objects do not have the same number of components.")
        end
        if G.isTransposed != F.isTransposed
            cheb_error("CHEBFUN:CHEBFUN3V:plus:transposed", "Dimension mismatch.")
        end
        F.components = [plus(F.components[jj], G.components[jj]) for jj in 1:nF]
    else
        cheb_error("CHEBFUN:CHEBFUN3V:plus:type", "Unrecongized input arguments")
    end
    return F
end
plus(G::Union{Number,AbstractArray{<:Number}}, F::ChebFun3v) = plus(F, G)
plus(f::ChebFun3, G::ChebFun3v) = plus(G, f)
"""Port of @chebfun3v/minus.m."""
minus(F::ChebFun3v, G) = plus(F, _c3v_uminus(G))
minus(F::Union{Number,AbstractArray{<:Number},ChebFun3}, G::ChebFun3v) = plus(F, uminus(G))
_c3v_uminus(G::Union{Number,AbstractArray{<:Number}}) = -G
_c3v_uminus(G) = uminus(G)

"""
    times(F, G)    (F .* G)

Port of @chebfun3v/times.m.
"""
function times(F::ChebFun3v, G)
    if isempty(F) || (G isa Union{ChebFun3,ChebFun3v,AbstractArray} && isempty(G))
        return ChebFun3v()
    end
    nF = F.nComponents
    F = copy(F)
    if G isa Union{Number,AbstractArray{<:Number}}
        if length(G) == 1
            F.components = [times(c, first(G)) for c in F.components]
        elseif size(G, 1) == nF || (F.isTransposed && size(G, 2) == nF)
            F.components = [times(F.components[jj], G[jj]) for jj in 1:nF]
        else
            cheb_error("CHEBFUN:CHEBFUN3V:times:double", "CHEBFUN3V and double size mismatch.")
        end
    elseif G isa ChebFun3v
        if nF != G.nComponents
            cheb_error("CHEBFUN:CHEBFUN3V:times:numel", "CHEBFUN3V components mismatch.")
        end
        F.components = [times(F.components[jj], G.components[jj]) for jj in 1:nF]
    elseif G isa ChebFun3
        F.components = [times(c, G) for c in F.components]
    else
        cheb_error("CHEBFUN:CHEBFUN3V:times:inputs", "Unrecognized input arguments.")
    end
    return F
end
times(G::Union{Number,AbstractArray{<:Number}}, F::ChebFun3v) = times(F, G)

"""
    mtimes(F, G)    (F * G)

Port of @chebfun3v/mtimes.m: scalar/matrix times ChebFun3v, ChebFun3 times
ChebFun3v, and the inner product `F' * G` of a row and a column ChebFun3v.
"""
mtimes(F::ChebFun3v, G::Union{ChebFun3v,Number,AbstractArray{<:Number},ChebFun3}) =
    _c3v_mtimes(F, G)
mtimes(F::Union{Number,AbstractArray{<:Number}}, G::ChebFun3v) = _c3v_mtimes(F, G)
function _c3v_mtimes(F, G)
    if (F isa Union{ChebFun3,ChebFun3v,AbstractArray} && isempty(F)) ||
       (G isa Union{ChebFun3,ChebFun3v,AbstractArray} && isempty(G))
        return ChebFun3v()
    end
    if F isa ChebFun3v && !(G isa ChebFun3v)
        if F.isTransposed
            # F = mtimes(G.', F.').'
            return _c3transposeArg(mtimes(_c3transposeArg(G), transpose(F)))
        end
    end
    if G isa ChebFun3v && !(F isa ChebFun3v)
        if G.isTransposed
            # F = mtimes(G.', F.').'
            return _c3transposeArg(mtimes(transpose(G), _c3transposeArg(F)))
        end
    end
    if F isa Union{Number,AbstractArray{<:Number}}        # doubles * CHEBFUN3V
        if length(F) == 1                                 # scalar * CHEBFUN3V
            const_ = first(F)
            H = copy(G)
            H.components = [mtimes(const_, c) for c in G.components]
            return H
        elseif size(F, 2) == G.nComponents                # matrix * column CHEBFUN3V
            vec_ = F isa AbstractVector ? reshape(F, 1, :) : F
            nG = G.nComponents
            if size(vec_, 1) == 1
                H = mtimes(vec_[1, 1], G.components[1])
                for jj in 2:nG
                    H = plus(H, mtimes(vec_[1, jj], G.components[jj]))
                end
                return H
            else
                store = [mtimes(vec_[jj:jj, :], G) for jj in 1:size(vec_, 1)]
                return chebfun3v(store)
            end
        end
        cheb_error("CHEBFUN:CHEBFUN3V:mtimes:double", "Dimension mismatch.")
    elseif G isa Union{Number,AbstractArray{<:Number}}    # CHEBFUN3V * double
        if length(G) == 1
            return mtimes(G, F)
        end
        cheb_error("CHEBFUN:CHEBFUN3V:mtimes:double", "CHEBFUN3V and double size mismatch.")
    elseif F isa ChebFun3v && G isa ChebFun3v
        if F.isTransposed && !G.isTransposed
            return dot(F, G)
        end
        cheb_error("CHEBFUN:CHEBFUN3V:mtimes:sizes", "Dimensions mismatch.")
    elseif F isa ChebFun3v && G isa ChebFun3
        return mtimes(G, F)
    end
    cheb_error("CHEBFUN:CHEBFUN3V:mtimes:inputs", "CHEBFUN3V can only mtimes to CHEBFUN3V or double")
end
# MATLAB `.'` of a double, a chebfun3v, or a chebfun3 (a 1x1 object:
# unchanged).
_c3transposeArg(a::AbstractArray) = permutedims(a)
_c3transposeArg(a::ChebFun3v) = transpose(a)
_c3transposeArg(a) = a

"""
    rdivide(F, G)    (F ./ G)

Port of @chebfun3v/rdivide.m.
"""
function rdivide(F::ChebFun3v, G::Union{ChebFun3v,ChebFun3,Number})
    if isempty(F) || (G isa Union{ChebFun3,ChebFun3v} && isempty(G))
        return ChebFun3v()
    end
    F = copy(F)
    if G isa ChebFun3v
        nF = F.nComponents
        F.components = [rdivide(F.components[jj], G.components[jj]) for jj in 1:nF]
    else
        F.components = [rdivide(c, G) for c in F.components]
    end
    return F
end
function rdivide(F::Union{ChebFun3,Number}, G::ChebFun3v)
    if (F isa ChebFun3 && isempty(F)) || isempty(G)
        return ChebFun3v()
    end
    H = copy(G)
    H.components = [rdivide(F, c) for c in G.components]
    return H
end

"""
    ldivide(F, G)    (F .\\ G)

Port of @chebfun3v/ldivide.m.
"""
ldivide(F::ChebFun3v, G::Union{ChebFun3v,ChebFun3,Number}) = _c3v_ldivide(F, G)
ldivide(F::Union{ChebFun3,Number}, G::ChebFun3v) = _c3v_ldivide(F, G)
function _c3v_ldivide(F, G)
    if (F isa Union{ChebFun3,ChebFun3v} && isempty(F)) || (G isa Union{ChebFun3,ChebFun3v} && isempty(G))
        return ChebFun3v()
    end
    if F isa Union{Number,ChebFun3}            # CHEBFUN3 .\ CHEBFUN3V
        H = copy(G)
        H.components = [ldivide(F, c) for c in G.components]
        return H
    elseif G isa Union{Number,ChebFun3}        # CHEBFUN3V .\ CHEBFUN3
        H = copy(F)
        H.components = [ldivide(c, G) for c in F.components]
        return H
    end
    nF = F.nComponents; nG = G.nComponents
    if nF != nG
        cheb_error("CHEBFUN:CHEBFUN3V:ldivide:dimensionMismatch",
                   "CHEBFUN3V do not have the same number of components.")
    end
    H = copy(F)
    H.components = [ldivide(F.components[j], G.components[j]) for j in 1:nF]
    return H
end

"""
    mrdivide(F::ChebFun3v, g)    (F / g, g a scalar or a chebfun3)

Port of @chebfun3v/mrdivide.m.
"""
function mrdivide(F::ChebFun3v, G)
    if isempty(F) || (G isa Union{ChebFun3,AbstractArray} && isempty(G))
        return ChebFun3v()
    end
    if !(G isa Number) && !(G isa ChebFun3)
        cheb_error("CHEBFUN:CHEBFUN3V:mrdivide:nonScalar",
                   "Division must be by a scalar or a CHEBFUN3 object.")
    end
    H = copy(F)
    if G isa Number
        H.components = [mrdivide(c, G) for c in F.components]
    else
        H.components = [rdivide(c, G) for c in F.components]
    end
    return H
end

"""
    mldivide(f, G::ChebFun3v)    (f \\ G, f a scalar or a chebfun3)

Port of @chebfun3v/mldivide.m.
"""
function mldivide(F, G::ChebFun3v)
    if (F isa Union{ChebFun3,AbstractArray} && isempty(F)) || isempty(G)
        return ChebFun3v()
    end
    if !(F isa Number) && !(F isa ChebFun3)
        cheb_error("CHEBFUN:CHEBFUN3V:mldivide:nonScalar",
                   "Division must be by a scalar or a CHEBFUN3.")
    end
    H = copy(G)
    if F isa Number
        H.components = [mldivide(F, c) for c in G.components]
    else
        H.components = [ldivide(F, c) for c in G.components]
    end
    return H
end

"""
    power(F, G)    (F .^ G)

Port of @chebfun3v/power.m: componentwise powers with a scalar.
"""
power(F::ChebFun3v, G::Union{ChebFun3v,Number}) = _c3v_power(F, G)
power(F::Number, G::ChebFun3v) = _c3v_power(F, G)
function _c3v_power(F, G)
    if (F isa ChebFun3v && isempty(F)) || (G isa ChebFun3v && isempty(G))
        return ChebFun3v()
    end
    if F isa Number                         # scalar .^ CHEBFUN3V
        H = copy(G)
        H.components = [power(F, c) for c in G.components]
        return H
    elseif G isa Number                     # CHEBFUN3V .^ scalar
        H = copy(F)
        H.components = [power(c, G) for c in F.components]
        return H
    end
    cheb_error("CHEBFUN:CHEBFUN3V:power:size", "CHEBFUN3V dimension mismatch.")
end

Base.:+(F::ChebFun3v, G::Union{ChebFun3v,ChebFun3,Number,AbstractArray{<:Number}}) = plus(F, G)
Base.:+(F::Union{ChebFun3,Number,AbstractArray{<:Number}}, G::ChebFun3v) = plus(F, G)
Base.:+(F::ChebFun3v) = F
Base.:-(F::ChebFun3v, G::Union{ChebFun3v,ChebFun3,Number,AbstractArray{<:Number}}) = minus(F, G)
Base.:-(F::Union{ChebFun3,Number,AbstractArray{<:Number}}, G::ChebFun3v) = minus(F, G)
Base.:-(F::ChebFun3v) = uminus(F)
Base.:*(F::ChebFun3v, G::Union{ChebFun3v,ChebFun3,Number,AbstractArray{<:Number}}) = mtimes(F, G)
Base.:*(F::Union{Number,AbstractArray{<:Number}}, G::ChebFun3v) = mtimes(F, G)
Base.:*(F::ChebFun3, G::ChebFun3v) = mtimes(F, G)
Base.:/(F::ChebFun3v, G) = mrdivide(F, G)
Base.:\(F::Union{Number,ChebFun3}, G::ChebFun3v) = mldivide(F, G)
chebbroadcastable(::Type{ChebFun3v}) = true
Base.BroadcastStyle(::Type{ChebFun3v}) = ChebStyle()
Base.broadcastable(f::ChebFun3v) = f

# ------------------------------------------------------------ calculus ------
"""
    diff(F::ChebFun3v, k = 1, dim = 1)

Port of @chebfun3v/diff.m: componentwise partial derivatives.
"""
function Base.diff(F::ChebFun3v, k = 1, dim = 1)
    isempty(F) && return F
    if k === nothing || (k isa AbstractArray && isempty(k))
        k = 1
    end
    F = copy(F)
    F.components = [diff(c, k, dim) for c in F.components]
    return F
end
"""Port of @chebfun3v/diffx.m."""
diffx(F::ChebFun3v, k = 1) = diff(F, k, 1)
"""Port of @chebfun3v/diffy.m."""
diffy(F::ChebFun3v, k = 1) = diff(F, k, 2)
"""Port of @chebfun3v/diffz.m."""
diffz(F::ChebFun3v, k = 1) = diff(F, k, 3)

"""
    H = cross(F::ChebFun3v, G::ChebFun3v)

Port of @chebfun3v/cross.m: the cross product of two 3-vectors.
"""
function cross(F::ChebFun3v, G::ChebFun3v)
    (isempty(F) || isempty(G)) && return ChebFun3v()
    Fc = F.components
    Gc = G.components
    if F.nComponents == 3 && G.nComponents == 3
        return vcat(vcat(minus(times(Fc[2], Gc[3]), times(Fc[3], Gc[2])),
                         minus(times(Fc[3], Gc[1]), times(Fc[1], Gc[3]))),
                    minus(times(Fc[1], Gc[2]), times(Fc[2], Gc[1])))
    end
    cheb_error("CHEBFUN:CHEBFUN3V:cross:components", "CHEBFUN3V objects must be both 3-vectors.")
end

"""
    G = curl(F::ChebFun3v)

Port of @chebfun3v/curl.m.
"""
function curl(F::ChebFun3v)
    isempty(F) && return ChebFun3v()
    Fc = F.components
    if F.nComponents == 3   # 3D curl
        return vcat(vcat(minus(diff(Fc[3], 1, 2), diff(Fc[2], 1, 3)),
                         minus(diff(Fc[1], 1, 3), diff(Fc[3], 1, 1))),
                    minus(diff(Fc[2], 1, 1), diff(Fc[1], 1, 2)))
    end
    cheb_error("CHEBFUN:CHEBFUN3V:curl:notSupported",
               "Defined only for CHEBFUN3V objects with three components.")
end

"""
    f = divergence(F::ChebFun3v)

Port of @chebfun3v/divergence.m.
"""
function divergence(F::ChebFun3v)
    isempty(F) && return ChebFun3()
    Fc = F.components
    if F.nComponents == 2
        return plus(diff(Fc[1], 1, 1), diff(Fc[2], 1, 2))
    elseif F.nComponents == 3
        diff1 = diff(Fc[1], 1, 1)
        diff2 = diff(Fc[2], 1, 2)
        diff3 = diff(Fc[3], 1, 3)
        vscales = [vscale(diff1) + vscale(diff2), vscale(diff3)]
        m = 51 # size of sampling grid
        LVals = sample(diff1, m, m, m) .+ sample(diff2, m, m, m) .+ sample(diff3, m, m, m)
        LVscale = mmaximum(vec(abs.(LVals)))
        if sum(vscales) == 0
            return chebfun3(0)
        end
        kappa = sum(vscales) / LVscale
        eps_ = chebfunpref().cheb3Prefs.chebfun3eps
        tol = eps_ * kappa
        d1 = diff1; d2 = diff2; d3 = diff3
        return chebfun3(VecOp((x, y, z) -> feval(d1, x, y, z) .+ feval(d2, x, y, z) .+
                                           feval(d3, x, y, z)), Fc[1].domain, "eps", tol)
    end
    cheb_error("CHEBFUN:CHEBFUN3V:divergence:notSupported", "Two or three components are needed.")
end
"""Port of @chebfun3v/div.m (same as `divergence`)."""
Base.div(F::ChebFun3v) = divergence(F)

"""
    g = divgrad(F::ChebFun3v)

Port of @chebfun3v/divgrad.m: `d2F1/dx2 + d2F2/dy2 + d2F3/dz2`.
"""
function divgrad(F::ChebFun3v)
    if F.nComponents != 3
        cheb_error("CHEBFUN:CHEBFUN3V:divgrad:components",
                   "Defined only for CHEBFUN3V objects with three components.")
    end
    Fc = F.components
    return plus(plus(diff(Fc[1], 2, 1), diff(Fc[2], 2, 2)), diff(Fc[3], 2, 3))
end

"""
    f = dot(F::ChebFun3v, G::ChebFun3v)

Port of @chebfun3v/dot.m: `sum_j conj(F_j) .* G_j`.
"""
function dot(F::ChebFun3v, G::ChebFun3v)
    (isempty(F) || isempty(G)) && return ChebFun3()
    nF = F.nComponents
    nG = G.nComponents
    if nG != nF
        cheb_error("CHEBFUN:CHEBFUN3V:dot:components",
                   "CHEBFUN3V objects should have the same number of components.")
    end
    Fc = [times(conj(F.components[jj]), G.components[jj]) for jj in 1:nF]
    f = chebfun3(0, G.components[1].domain)
    for jj in 1:nF
        f = plus(f, Fc[jj])
    end
    return f
end

"""
    L = laplacian(F::ChebFun3v)

Port of @chebfun3v/laplacian.m: componentwise Laplacian.
"""
function laplacian(F::ChebFun3v)
    isempty(F) && return ChebFun3v()
    L = copy(F)
    L.components = [laplacian(c) for c in F.components]
    return L
end
"""Port of @chebfun3v/lap.m."""
lap(F::ChebFun3v) = laplacian(F)

"""
    J = jacobian(F::ChebFun3v)

Port of @chebfun3v/jacobian.m: the determinant of the Jacobian matrix of a
3-component ChebFun3v.
"""
function jacobian(F::ChebFun3v)
    isempty(F) && return Float64[]
    if F.nComponents != 3
        cheb_error("CHEBFUN:CHEBFUN3V:jacobian:notSquare", "Jacobian matrix is not square.")
    end
    Fxc = diff(F, 1, 1).components
    Fyc = diff(F, 1, 2).components
    Fzc = diff(F, 1, 3).components
    t1 = times(Fxc[1], minus(times(Fyc[2], Fzc[3]), times(Fzc[2], Fyc[3])))
    t2 = times(Fyc[1], minus(times(Fxc[2], Fzc[3]), times(Fzc[2], Fxc[3])))
    t3 = times(Fzc[1], minus(times(Fxc[2], Fyc[3]), times(Fyc[2], Fxc[3])))
    return plus(minus(t1, t2), t3)
end

"""
    v = norm(F::ChebFun3v)

Port of @chebfun3v/norm.m: `sqrt(sum_j norm(F_j)^2)`.
"""
function norm(F::ChebFun3v)
    isempty(F) && return Float64[]
    v = 0.0
    for c in F.components
        v = v + norm(c)^2
    end
    return sqrt(v)
end

"""
    v = integral(F::ChebFun3v, C)

Port of @chebfun3v/integral.m: the line integral of the vector field `F`
along the curve `C` (a ChebFun with three columns).
"""
function integral(F::ChebFun3v, curve)
    if F.nComponents != 3
        cheb_warn("CHEBFUN:CHEBFUN3V:integral", "three components are needed as a chebfun3v.")
        return nothing
    end
    pref = chebfunpref()
    pref.techPrefs.chebfuneps = eps() * _c3maxscalar(vscale(curve))
    cX = curve[:, 1]
    cY = curve[:, 2]
    cZ = curve[:, 3]
    F1, F2, F3 = F.components
    P_handle = VecOp(t -> feval(F1, feval(cX, t), feval(cY, t), feval(cZ, t)))
    Q_handle = VecOp(t -> feval(F2, feval(cX, t), feval(cY, t), feval(cZ, t)))
    R_handle = VecOp(t -> feval(F3, feval(cX, t), feval(cY, t), feval(cZ, t)))
    P = chebfun(P_handle, curve.domain, pref)
    Q = chebfun(Q_handle, curve.domain, pref)
    R = chebfun(R_handle, curve.domain, pref)
    dc = diff(curve)
    return sum(plus(plus(times(P, dc[:, 1]), times(Q, dc[:, 2])), times(R, dc[:, 3])))
end

"""
    v = integral2(F::ChebFun3v, S)

Port of @chebfun3v/integral2.m: the flux of `F` through the surface
parametrised by the chebfun2v `S`.
"""
function integral2(F::ChebFun3v, S)
    if F.nComponents != 3
        cheb_error("CHEBFUN:CHEBFUN3V:integral2:dimChebfun3v",
                   "The chebfun3v object must have 3 components.")
    end
    if _c3isa(S, :ChebFun2v)
        if S.nComponents != 3
            cheb_error("CHEBFUN:CHEBFUN3V:integral2:dimChebfun2v",
                       "The parametrisation must have 3 components.")
        end
    else
        cheb_error("CHEBFUN:CHEBFUN3V:integral2:notaChebfun2v",
                   "The parametrisation must be a chebfun2v object.")
    end
    F1, F2, F3 = F.components
    S1 = S.components[1]; S2 = S.components[2]; S3 = S.components[3]
    FS1 = (x, y) -> feval(F1, feval(S1, x, y), feval(S2, x, y), feval(S3, x, y))
    FS2 = (x, y) -> feval(F2, feval(S1, x, y), feval(S2, x, y), feval(S3, x, y))
    FS3 = (x, y) -> feval(F3, feval(S1, x, y), feval(S2, x, y), feval(S3, x, y))
    FS = chebfun2v(FS1, FS2, FS3, S1.domain)
    dS = normal(S)
    return sum2(dot(FS, dS))
end

"""
    r = root(F::ChebFun3v)
    rx, ry, rz = root(F::ChebFun3v; nargout = 3)

Port of @chebfun3v/root.m: one common root of the three components.
"""
function root(F::ChebFun3v; nargout::Int = 1)
    isempty(F) && return Float64[]
    r = root(F.components[1], F.components[2], F.components[3])
    nargout <= 1 && return r
    return r[1], r[2], r[3]
end

"""
    r = roots(F::ChebFun3v)

Port of @chebfun3v/roots.m: calls `roots(f, g, h)` on the components (MATLAB
Chebfun has no chebfun3 `roots` method; this errors as in MATLAB).
"""
function roots(F::ChebFun3v; nargout::Int = 1)
    isempty(F) && return Float64[]
    r = roots(F.components[1], F.components[2], F.components[3])
    nargout <= 1 && return r
    return r[:, 1], r[:, 2], r[:, 3]
end

# -------------------------------------------------------------- compose -----
"""
    compose(F::ChebFun3v, op)

Port of @chebfun3v/compose.m: `op(F)` for a chebfun2/chebfun2v `op` (two
components) or a chebfun3/ChebFun3v `op` (three components).
"""
function compose(f::ChebFun3v, op)
    if isempty(f) || (op isa Union{ChebFun3,ChebFun3v} && isempty(op))
        if op isa ChebFun3v || _c3isa(op, :ChebFun2v)
            return ChebFun3v()
        else
            return ChebFun3()
        end
    end
    if f.nComponents == 1 && (_c3isa(op, :ChebFun2) || _c3isa(op, :ChebFun2v))
        F = vcat(real(f), imag(f))
        return compose(F, op)
    end
    if !isreal(f)
        cheb_error("CHEBFUN:CHEBFUN3V:COMPOSE:Complex", "The first CHEBFUN3V object must be real-valued.")
    end
    if f.nComponents == 1
        return compose(f.components[1], op)
    elseif f.nComponents == 2
        if _c3isa(op, :ChebFun2)
            f1 = f.components[1]
            f2 = f.components[2]
            rangef = minandmax3est(f)          # Estimate of image(f).
            tol = 100 * chebfun3eps() * max(vscale(f), _c3maxscalar(vscale(op))) *
                  norm(f1.domain, Inf)
            if !isSubset(rangef, op.domain, tol)
                cheb_error("CHEBFUN:CHEBFUN3V:COMPOSE:DomainMismatch2",
                           "OP(F) is not defined, since image(F) is not contained in domain(OP).")
            end
            pref = chebfunpref()
            if isPeriodicTech(f)
                pref.tech = _c3tech(f1.rows[:, 1])
            end
            o = op
            return chebfun3(VecOp((x, y, z) -> _c3feval2(o, feval(f1, x, y, z), feval(f2, x, y, z))),
                            f1.domain, pref)
        elseif _c3isa(op, :ChebFun2v)
            F = compose(f, op.components[1])
            for jj in 2:op.nComponents
                F = vcat(F, compose(f, op.components[jj]))
            end
            return F
        end
        cheb_error("CHEBFUN:CHEBFUN3V:COMPOSE:OP2",
                   "Can compose only with a CHEBFUN2 or CHEBFUN2V, since F has 2 components.")
    elseif f.nComponents == 3
        if op isa ChebFun3
            f1, f2, f3 = f.components
            rangef = minandmax3est(f)          # Estimate of image(f).
            tol = 100 * chebfun3eps() * max(vscale(f), vscale(op)) * norm(f1.domain, Inf)
            if !isSubset(rangef, op.domain, tol)
                cheb_error("CHEBFUN:CHEBFUN3V:COMPOSE:DomainMismatch3",
                           "OP(F) is not defined, since image(F) is not contained in domain(OP).")
            end
            pref = chebfunpref()
            if isPeriodicTech(f)
                pref.tech = _c3tech(f1.rows[:, 1])
            end
            o = op
            return chebfun3(VecOp((x, y, z) -> feval(o, feval(f1, x, y, z), feval(f2, x, y, z),
                                                     feval(f3, x, y, z))), f1.domain, pref)
        elseif op isa ChebFun3v
            F = compose(f, op.components[1])
            for jj in 2:op.nComponents
                F = vcat(F, compose(f, op.components[jj]))
            end
            return F
        end
        cheb_error("CHEBFUN:CHEBFUN3V:COMPOSE:OP3",
                   "Can compose only with a CHEBFUN3 or CHEBFUN3V, since F has 3 components.")
    end
    return f
end

# ------------------------------------------------------- plotting data ------
"""
    xx, yy, zz, vals1, vals2, vals3 = quiver3Data(F::ChebFun3v)

Data part of @chebfun3v/quiver3.m: the 7 x 7 x 7 grid and the values of the
three components on it (no graphics).
"""
function quiver3Data(F::ChebFun3v, varargin...)
    numpts = 7
    isempty(F) && return nothing
    nF = F.nComponents
    if nF == 2
        cheb_error("CHEBFUN:CHEBFUN3V:quiver3:badInputs1", "Needs three CHEBFUN3 objects.")
    end
    dom = F.components[1].domain
    x = linspace(dom[1], dom[2], numpts)
    y = linspace(dom[3], dom[4], numpts)
    z = linspace(dom[5], dom[6], numpts)
    xx, yy, zz = _c3ndgrid(x, y, z)
    vals1 = feval(F.components[1], xx, yy, zz)
    vals2 = feval(F.components[2], xx, yy, zz)
    vals3 = feval(F.components[3], xx, yy, zz)
    return xx, yy, zz, vals1, vals2, vals3
end
