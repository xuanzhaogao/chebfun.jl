# Port of chebpts.m, chebpts3.m, trigpts.m, paduapts.m, chebkind.m,
# chebfuneps.m.

_chebtechtype(kind) = kind == 1 ? ChebTech1 : (kind == 2 ? ChebTech2 :
    cheb_error("CHEBFUN:chebpts:type", "Unknown point type."))

"""
    x = chebpts(n)
    x = chebpts(n, dom)
    x = chebpts(n, kind)           (kind = 1 or 2, a scalar)
    x = chebpts(n, dom, kind)
    x, w, v, t = chebpts(n, dom, kind; nargout=4)

Port of chebpts.m: Chebyshev points of the 1st or 2nd (default) kind in `dom`
(default `chebfunpref().domain`), Clenshaw-Curtis / Fejer weights `w`,
barycentric weights `v` and angles `t`.  If `n` is a vector of length
`length(dom)-1`, the stacked points of each subinterval are returned.
Outputs beyond the first are returned only when `nargout > 1` (as a tuple).
`x`, `v`, `t` are column Vectors; `w` (a MATLAB row vector) is a Vector.
"""
function chebpts(n::Union{Real,AbstractVector{<:Real}}, dom = nothing, type = nothing; nargout::Int = 1)
    # Parse inputs:
    if dom !== nothing && type === nothing
        if length(dom) == 1
            type = dom isa AbstractArray ? dom[1] : dom
            dom = chebfunpref().domain
        else
            type = 2
        end
    end
    if dom === nothing
        dom = chebfunpref().domain
        type = type === nothing ? 2 : type
    end
    dom = floatvec(dom)
    nv = n isa Real ? [Int(n)] : Int.(collect(n))

    # Verify that the number of points requested and the domains match:
    if length(nv) == 1 && length(dom) > 1
        dom = dom[[1, end]]
    elseif length(nv) != length(dom) - 1
        cheb_error("CHEBFUN:chebpts:mismatchND", "Vector N does not match domain D.")
    end

    T = _chebtechtype(type)

    if length(nv) == 1
        nn = nv[1]
        x = chebpts(T, nn)
        x = _chebpts_scaleNodes(x, dom)
        w = v = t = nothing
        if nargout > 1
            w = quadwts(T, nn)
            w = _chebpts_scaleWeights(w, dom)
        end
        if nargout > 2
            v = barywts(T, nn)
            if type == 1
                v = v ./ norm(v, Inf)
            end
        end
        if nargout > 3
            t = angles(T, nn)
        end
    else
        xs = Vector{Vector{Float64}}(undef, length(nv))
        ws = Vector{Vector{Float64}}(undef, length(nv))
        vs = Vector{Vector{Float64}}(undef, length(nv))
        for k in eachindex(nv)
            xs[k] = _chebpts_scaleNodes(chebpts(T, nv[k]), dom[k:k+1])
            if nargout > 1
                ws[k] = _chebpts_scaleWeights(quadwts(T, nv[k]), dom[k:k+1])
            end
            if nargout > 2
                vs[k] = barywts(T, nv[k])
            end
        end
        x = reduce(vcat, xs; init = Float64[])
        w = nargout > 1 ? reduce(vcat, ws; init = Float64[]) : nothing
        v = nargout > 2 ? reduce(vcat, vs; init = Float64[]) : nothing
        t = nothing
        if nargout > 3
            a = dom[1]
            b = dom[end]
            tmp = (x .- a) ./ (b - a) .- (b .- x) ./ (b - a)
            t = acos.(tmp)
        end
    end
    nargout <= 1 && return x
    return (x, w, v, t)[1:min(nargout, 4)]
end

function _chebpts_scaleNodes(x, dom)
    if dom[1] == -1 && dom[2] == 1
        return x
    end
    return dom[2] .* (x .+ 1) ./ 2 .+ dom[1] .* (1 .- x) ./ 2
end

function _chebpts_scaleWeights(w, dom)
    if dom[1] == -1 && dom[2] == 1
        return w
    end
    return ((dom[2] - dom[1]) / 2) .* w
end

"""
    xx, yy, zz = chebpts3(nx)
    xx, yy, zz = chebpts3(nx, ny, nz, dom=[-1,1,-1,1,-1,1], kind=2)

Port of chebpts3.m: 3D tensor product Chebyshev grid (`ndgrid` ordering).
Always returns the tuple `(xx, yy, zz)` of nx x ny x nz arrays.
"""
function chebpts3(nx::Integer, ny::Integer = nx, nz::Integer = nx, dom = nothing, kind = 2)
    if dom !== nothing
        dom = floatvec(dom)
        if length(dom) != 6
            cheb_error("CHEBFUN:chebpts3:domain", "Unrecognised domain.")
        end
    else
        dom = [-1.0, 1.0, -1.0, 1.0, -1.0, 1.0]
    end
    x = chebpts(nx, dom[1:2], kind)
    y = chebpts(ny, dom[3:4], kind)
    z = chebpts(nz, dom[5:6], kind)
    xx = [x[i] for i in 1:nx, j in 1:ny, k in 1:nz]
    yy = [y[j] for i in 1:nx, j in 1:ny, k in 1:nz]
    zz = [z[k] for i in 1:nx, j in 1:ny, k in 1:nz]
    return xx, yy, zz
end

"""
    x = trigpts(n)
    x = trigpts(n, dom)
    x, w = trigpts(n, dom; nargout=2)

Port of trigpts.m: `n` equispaced points in `[-1, 1)` (or `dom`) and the
trapezoidal quadrature weights `w`.
"""
function trigpts(n::Real, dom = nothing; nargout::Int = 1)
    if n <= 0
        return nargout <= 1 ? Float64[] : (Float64[], Float64[])
    end
    n = Int(n)
    x = linspace(-pi, pi, n + 1)
    x = x ./ pi
    x = (x .- x[end:-1:1]) ./ 2      # enforce symmetry
    x = x[1:end-1]
    w = nothing
    if nargout > 1
        w = quadwts(TrigTech, n)
    end
    if dom !== nothing
        d = floatvec(dom)
        x = (d[2] - d[1]) .* x ./ 2 .+ (d[1] + d[2]) / 2
        if nargout > 1
            w = w .* ((d[2] - d[1]) / 2)
        end
    end
    nargout <= 1 && return x
    return x, w
end

"""
    xy = paduapts(n, dom=[-1,1,-1,1])
    xy, idx = paduapts(n, dom; nargout=2)

Port of paduapts.m: Padua points of degree `n` as an N x 2 matrix,
N = (n+1)(n+2)/2.  `idx` is the logical index into the (n+2) x (n+1)
Chebyshev tensor grid.
"""
function paduapts(n::Integer, dom = [-1.0, 1.0, -1.0, 1.0]; nargout::Int = 1)
    dom = floatvec(dom)
    if n == 0
        xy = reshape(dom[[1, 3]], 1, 2)
        return nargout <= 1 ? xy : (xy, nothing)
    end
    xn1 = chebpts(n + 1, dom[1:2], 2)
    xn2 = chebpts(n + 2, dom[3:4], 2)
    xn1 = xn1[end:-1:1]
    xn2 = xn2[end:-1:1]
    # [x1, x2] = meshgrid(xn1, xn2): (n+2) x (n+1)
    x1 = [xn1[j] for i in 1:n+2, j in 1:n+1]
    x2 = [xn2[i] for i in 1:n+2, j in 1:n+1]
    idx = trues((n + 1) * (n + 2))
    idx[1:2:end] .= false
    if isodd(n)
        idx = reshape(idx, n + 2, n + 1)
    else
        idx = permutedims(reshape(idx, n + 1, n + 2))
    end
    xy = [x1[idx] x2[idx]]
    return nargout <= 1 ? xy : (xy, idx)
end

"""
    chebkind()      -> current default Chebyshev kind (0 if not a chebtech)
    chebkind(k)     -> set the default tech to ChebTech1 (k = 1, "1", "1st")
                       or ChebTech2 (k = 2, "2", "2nd"); returns k.

Port of chebkind.m.
"""
function chebkind()
    tech = chebfunpref().tech
    if tech === ChebTech1
        return 1
    elseif tech === ChebTech2
        return 2
    else
        return 0
    end
end
function chebkind(kind)
    if (kind isa Number && kind == 1) || (kind isa AbstractString && kind in ("1", "1st"))
        chebfunpref_setDefaults(:tech, ChebTech1)
        return 1
    elseif (kind isa Number && kind == 2) || (kind isa AbstractString && kind in ("2", "2nd"))
        chebfunpref_setDefaults(:tech, ChebTech2)
        return 2
    else
        cheb_error("CHEBFUN:chebkind:unknown",
                   "Unknown input to CHEBKIND(). Valid options are 1 or 2.")
    end
end

"""
    chebfuneps()           -> current default chebfuneps
    chebfuneps(val)        -> set the default chebfuneps (number or numeric string)
    chebfuneps("factory")  -> reset to the factory value

Port of chebfuneps.m.
"""
chebfuneps() = chebfunpref().techPrefs.chebfuneps
function chebfuneps(val)
    if val isa AbstractString && lowercase(val) == "factory"
        chebfunpref_setDefaults(:chebfuneps, "factory")
    else
        if val isa AbstractString
            v = tryparse(Float64, val)
            v === nothing && cheb_error("CHEBFUN:chebfuneps:unknownOption",
                                        "Unknown CHEBFUNEPS option.")
            val = v
        end
        if val isa Number
            chebfunpref_setDefaults(:chebfuneps, val)
        else
            cheb_error("CHEBFUN:chebfuneps:unknownOption", "Unknown CHEBFUNEPS option.")
        end
    end
    return nothing
end
