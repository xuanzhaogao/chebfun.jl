# Port of @bndfun: functions on bounded intervals [a, b].

# ---------------------------------------------------------- constructor -----
"""
    bndfun(op, data=MStruct(), pref=chebfunpref())

MATLAB constructor `bndfun(op, data, pref)`.  `data.domain` (default
`pref.domain`) is the interval [a, b]; `data.hscale`, `data.vscale`,
`data.exponents`, `data.singType` are passed on to the ONEFUN constructor.
`op` may be a Julia function (evaluated pointwise), a `VecOp`, a matrix of
values, `ValsCoeffs(nothing, coeffs)` or a ONEFUN.  `bndfun()` is empty.
"""
function bndfun(op = nothing, data = nothing, pref = nothing)
    # Construct an empty bndfun:
    if _cf_isemptyop(op)
        return BndFun(Float64[], nothing, nothing)
    end

    # Obtain preferences and data:
    data = _cf_isemptydata(data) ? MStruct() : copy(data)
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)
    data = _bndfun_parseDataInputs(data, pref)

    # Check the domain input.
    dom = data.domain
    if length(dom) != 2 || !(dom[2] - dom[1] > 0)
        cheb_error("CHEBFUN:BNDFUN:bndfun:badDomain",
                   "Domain argument should be a row vector with two entries in increasing order.")
    elseif any(isinf, dom)
        cheb_error("CHEBFUN:BNDFUN:bndfun:unboundedDomain",
                   "Should not encounter unbounded domain in bndfun class.")
    end

    # Remap the OP to be a function on [-1, 1].
    data.hscale = data.hscale / (dom[2] - dom[1])
    linmap = createMap(BndFun, dom)
    if op isa Function && dom != [-1.0, 1.0]
        op = opcompose(op, linmap.For)
    end

    # Call the ONEFUN constructor:
    onefun = onefun_constructor(op, data, pref)

    # Add fields:
    return BndFun(dom, linmap, onefun)
end

# Parse the DATA input to the BNDFUN constructor.
function _bndfun_parseDataInputs(data, pref)
    if !isfield(data, :domain) || _isemptyval(data.domain)
        data.domain = pref.domain
    end
    data.domain = Float64.(vec(collect(data.domain)))
    if !isfield(data, :hscale) || _isemptyval(data.hscale)
        data.hscale = mnorm(data.domain, Inf)
    end
    return data
end

"""Port of bndfun.make: `make(BndFun, args...) = bndfun(args...)`."""
make(::Type{BndFun}, args...) = bndfun(args...)

"""Port of bndfun.createMap: the linear map from [-1,1] to `ends`."""
createMap(::Type{BndFun}, ends) = mapping_linear(ends)

# ------------------------------------------------------------- methods ------
"""
    changeMap(f::BndFun, newdom)

Port of @bndfun/changeMap.m: map the BNDFUN `f` to the domain `newdom`.
"""
function changeMap(f::BndFun, newdom)
    f = copy(f)
    f.mapping = mapping_linear(newdom)
    f.domain = newdom
    return f
end

"""Port of @bndfun/circconv.m: circular convolution (periodic ONEFUNs)."""
function circconv(f::BndFun, g::BndFun)
    rescaleFactor = 0.5 * (f.domain[2] - f.domain[1])
    return circconv(f.onefun, g.onefun) * rescaleFactor
end

"""
    compose(f::BndFun, op)          # OP(F), or G(F) if op is a BndFun
    compose(f::BndFun, op, g)       # OP(F, G)
    compose(f::BndFun, op, g, data, pref)

Port of @bndfun/compose.m.  `g === nothing` (MATLAB `[]`) gives OP(F).
"""
function compose(f::BndFun, op)
    f = copy(f)
    if op isa BndFun     # Composition of two BNDFUN objects ( out = g(f) )
        g = op
        fMapped = g.mapping.Inv(f.onefun)
        f.onefun = compose(fMapped, g.onefun)
    else                 # Standard composition ( out = OP(F) )
        f.onefun = compose(f.onefun, op)
    end
    return f
end
function compose(f::BndFun, op, g)
    # out = OP(F,G). No preferences passed.
    f = copy(f)
    f.onefun = compose(f.onefun, op, g.onefun)
    return f
end
function compose(f::BndFun, op, g, data, pref = nothing)
    # out = OP(F,G). Data (and maybe prefs) passed.
    pref = pref === nothing ? chebfunpref() : chebfunpref(pref)
    data = _cf_isemptydata(data) ? nothing : data
    f = copy(f)
    if g === nothing || (g isa AbstractArray && isempty(g))
        f.onefun = compose(f.onefun, op, nothing, data, pref)
    else
        f.onefun = compose(f.onefun, op, g.onefun, data, pref)
    end
    return f
end

"""
    cumsum(f::BndFun, dim=1)

Port of @bndfun/cumsum.m: indefinite integral of `f` with value 0 at the left
endpoint (`dim = 1`), or cumulative sum over the columns (`dim = 2`).  If the
ONEFUN integral is returned in two pieces (a SINGFUN with singularities at
both ends), a vector of two BNDFUNs is returned (MATLAB cell output).
"""
function cumsum(f::BndFun, dim::Integer = 1)
    # Trivial case:
    if isempty(f)
        return f
    end

    if dim == 1
        # Compute the indefinite integral of the ONEFUN:
        g = cumsum(f.onefun)

        if g isa AbstractVector
            # The ONEFUN integral was returned in two pieces.
            dom = f.domain
            mid = (dom[1] + dom[2]) / 2
            d1 = [dom[1], mid]
            d2 = [mid, dom[2]]
            f1 = BndFun(d1, createMap(BndFun, d1), g[1] * (d1[2] - d1[1]))
            f2 = BndFun(d2, createMap(BndFun, d2), g[2] * (d2[2] - d2[1]))
            return [f1, f2]
        else
            # Rescale the result by the derivative of the linear map:
            f = copy(f)
            f.onefun = (0.5 * (f.domain[2] - f.domain[1])) * g
        end
    elseif dim == 2
        f = copy(f)
        f.onefun = cumsum(f.onefun, dim)
    else
        cheb_error("CHEBFUN:BNDFUN:cumsum:input", "The third argument is unrecognizable.")
    end
    return f
end

"""
    diff(f::BndFun, k=1, dim=1)

Port of @bndfun/diff.m: `k`-th derivative of `f` (`dim = 1`) or `k`-th
difference across the columns (`dim = 2`).
"""
function diff(f::BndFun, k = 1, dim::Integer = 1)
    if k === nothing || (k isa AbstractArray && isempty(k))
        k = 1
    end
    isempty(f) && return f
    # Rescaling factor, (b - a)/2, to the kth power:
    rescaleFactork = mpower(0.5 * (f.domain[2] - f.domain[1]), k)
    f = copy(f)
    if dim == 1
        f.onefun = diff(f.onefun, k, dim) / rescaleFactork
    else
        f.onefun = diff(f.onefun, k, dim)
    end
    return f
end

"""Port of @bndfun/feval.m: evaluate `f` at the points `x`."""
function feval(f::BndFun, x, args...)
    # Map the input:
    x = _cf_arr(x)
    z = f.mapping.Inv(x)
    # Evaluate the onefun:
    return feval(f.onefun, z)
end

"""Port of @bndfun/flipud.m: flip/reverse a BNDFUN object."""
flipud(f::BndFun) = _cf_unary(f, o -> flipud(o))

"""Port of @bndfun/fracInt.m: fractional integral of order `mu`."""
function fracInt(f::BndFun, mu)
    scl = mpower((f.domain[2] - f.domain[1]) / 2, mu)
    f = copy(f)
    if !(f.onefun isa SingFun)
        f.onefun = singfun(f.onefun)
    end
    f.onefun = scl * fracInt(f.onefun, mu)
    return f
end

"""
    innerProduct(f::BndFun, g::BndFun)

Port of @bndfun/innerProduct.m: the L2 inner product of `f` and `g` (an
m x n matrix for array-valued `f` and `g`).
"""
function innerProduct(f::BndFun, g::BndFun)
    if isempty(f) || isempty(g)
        return Float64[]
    end
    rescaleFactor = 0.5 * (f.domain[2] - f.domain[1])
    return innerProduct(f.onefun, g.onefun) * rescaleFactor
end
function innerProduct(f::BndFun, g::_CFNum)
    isempty(f) || isempty(g) ? Float64[] :
    cheb_error("CHEBFUN:BNDFUN:innerProduct:input",
               "innerProduct() only operates on two BNDFUN objects.")
end
function innerProduct(f::_CFNum, g::BndFun)
    isempty(f) || isempty(g) ? Float64[] :
    cheb_error("CHEBFUN:BNDFUN:innerProduct:input",
               "innerProduct() only operates on two BNDFUN objects.")
end

"""
    mldivide(A::BndFun, B::BndFun)   /  A \\ B

Port of @bndfun/mldivide.m: least-squares solution of `A*X = B`.
"""
mldivide(A::BndFun, B::BndFun) = A.onefun \ B.onefun
mldivide(A::BndFun, B::_CFNum) = _bndfun_mldivide_error()
mldivide(A::_CFNum, B::BndFun) = _bndfun_mldivide_error()
_bndfun_mldivide_error() =
    cheb_error("CHEBFUN:BNDFUN:mldivide:bndfunMldivideUnknown",
               "Arguments to BNDFUN mldivide must both be BNDFUN objects")
Base.:\(A::BndFun, B::BndFun) = mldivide(A, B)
Base.:\(A::BndFun, B::_CFNum) = mldivide(A, B)
Base.:\(A::_CFNum, B::BndFun) = mldivide(A, B)

"""
    mrdivide(A, B)   /  A / B

Port of @bndfun/mrdivide.m: BNDFUN / double (least squares for a matrix) and
double / BNDFUN.
"""
function mrdivide(A::BndFun, B::_CFNum)
    if (size(B, 2) != size(A, 2)) && !(_cf_isdouble(B) && length(B) == 1)
        cheb_error("CHEBFUN:BNDFUN:mrdivide:size", "Matrix dimensions must agree.")
    elseif _cf_isdouble(B)    # BNDFUN / double
        X = copy(A)
        if length(B) == 1
            X.onefun = X.onefun / _cf_float(B)    # mrdivide of the onefun
        else
            X.onefun = A.onefun / _cf_float(B)
        end
        return X
    end
    cheb_error("CHEBFUN:BNDFUN:mrdivide:badArg",
               "bndfun/$(_cf_mclass(B)) is not well-defined.")
end
function mrdivide(A::_CFNum, B::BndFun)
    if size(B, 2) != size(A, 2)
        cheb_error("CHEBFUN:BNDFUN:mrdivide:size", "Matrix dimensions must agree.")
    elseif _cf_isdouble(A)    # double / BNDFUN
        X = copy(B)
        X.onefun = _cf_float(A) / B.onefun
        return X / (0.5 * (B.domain[2] - B.domain[1]))
    end
    cheb_error("CHEBFUN:BNDFUN:mrdivide:badArg",
               "$(_cf_mclass(A))/bndfun is not well-defined.")
end
function mrdivide(A::BndFun, B::BndFun)
    if size(B, 2) != size(A, 2)
        cheb_error("CHEBFUN:BNDFUN:mrdivide:size", "Matrix dimensions must agree.")
    end
    cheb_error("CHEBFUN:BNDFUN:mrdivide:bndfunDivBndfun",
               "Use ./ to divide BNDFUN by a BNDFUN.")
end
Base.:/(A::BndFun, B::_CFNum) = mrdivide(A, B)
Base.:/(A::_CFNum, B::BndFun) = mrdivide(A, B)
Base.:/(A::BndFun, B::BndFun) = mrdivide(A, B)

"""
    plotData(f::BndFun, g=nothing, h=nothing)

Port of @bndfun/plotData.m: data (an MStruct) for plotting `f` (or `f`
against `g`, or a 3D plot of `f`, `g`, `h`).
"""
function plotData(f::BndFun, g = nothing, h = nothing)
    if g === nothing || (g isa AbstractArray && isempty(g))
        # PLOT(F):
        data = plotData(f.onefun)
        # Map the 'x' data using the BNDFUN map
        data.xLine = f.mapping.For(data.xLine)
        data.xPoints = f.mapping.For(data.xPoints)
        # Get the jump data
        data.xJumps = [f.domain[1]; NaN; f.domain[2]]
        data.yJumps = _classicfun_getJumps(f, data.yLine)
        data.xLim = copy(f.domain)
    elseif h === nothing
        # PLOT(F, G):
        data = plotData(f.onefun, g.onefun)
        data.xJumps = _classicfun_getJumps(f, data.xLine)
        data.yJumps = _classicfun_getJumps(g, data.yLine)
    else
        # PLOT3(F, G, H):
        data = plotData(f.onefun, g.onefun, h.onefun)
        data.xJumps = _classicfun_getJumps(f, data.xLine)
        data.yJumps = _classicfun_getJumps(g, data.yLine)
        data.zJumps = _classicfun_getJumps(h, data.zLine)
    end
    return data
end

# Get the jumps in a FUN; jumps at infinite end values are replaced by the
# neighbouring line values.
function _classicfun_getJumps(f, fLine)
    lvalF = copy(Matrix(rowmat(get(f, :lval))))
    rvalF = copy(Matrix(rowmat(get(f, :rval))))
    fLine = floatmat(fLine)
    T = promote_type(eltype(lvalF), eltype(rvalF), eltype(fLine))
    lvalF = Matrix{T}(lvalF)
    rvalF = Matrix{T}(rvalF)
    ind = vec(isinf.(lvalF))
    lvalF[1, ind] = fLine[2, ind]
    ind = vec(isinf.(rvalF))
    rvalF[1, ind] = fLine[end-1, ind]
    myNaN = fill(NaN, size(lvalF))
    return [lvalF; myNaN; rvalF]
end

"""
    poly(f::BndFun)

Port of @bndfun/poly.m: polynomial coefficients (descending powers; one row
per column of `f`) of the BNDFUN `f` on its domain.
"""
function poly(f::BndFun)
    if isempty(f)
        return Float64[]
    end

    # Get the polynomial coefficients on [-1, 1]:
    onefunPoly = poly(f.onefun)
    onefunPoly = onefunPoly isa AbstractVector ? permutedims(onefunPoly) : onefunPoly
    m, n = size(onefunPoly)

    # Rescale to the domain of f:
    a = f.domain[1]
    b = f.domain[2]
    if (a != -1) || (b != 1)
        alpha = 2 / (b - a)
        beta = -(b + a) / (b - a)
        out = onefunPoly[:, end:-1:1]
        out = Matrix{promote_type(eltype(out), Float64)}(out)
        for j in 0:n-1
            k = j:n-1
            binom = mround.(mexp(loggamma.(Float64.(k) .+ 1) .- loggamma.(Float64.(k) .- j .+ 1) .-
                                 loggamma(j + 1.0)))
            bba = repeat(transpose(binom .* mpower.(beta, Float64.(k .- j)) .* mpower(alpha, Float64(j))), m, 1)
            out[:, j+1] = sum(out[:, k.+1] .* bba; dims = 2)
        end
        out = out[:, end:-1:1]
    else
        out = onefunPoly
    end
    return out
end

"""
    qr(f::BndFun, args...; nargout=1)

Port of @bndfun/qr.m: QR factorisation of an array-valued BNDFUN.  Returns
`Q` (nargout = 1), `(Q, R)` (nargout = 2) or `(Q, R, E)` (nargout = 3, `E` a
permutation matrix, or vector with the option "vector").
"""
function qr(f::BndFun, args...; nargout::Int = 1)
    # Deal with empty case:
    if isempty(f)
        return nargout == 1 ? f : (nargout == 2 ? (f, Float64[]) : (f, Float64[], Float64[]))
    end

    # Rescaling factor, (b - a)/2
    rescaleFactor = 0.5 * (f.domain[2] - f.domain[1])

    # Call QR on the ONEFUN of f:
    Q = copy(f)
    if nargout == 3
        Qo, R, E = qr(f.onefun, args...; nargout = 3)
    else
        Qo, R = qr(f.onefun, args...; nargout = 2)
    end
    Q.onefun = Qo

    # Rescale so that Q is orthonormal on the domain of f:
    Q = Q / sqrt(rescaleFactor)
    R = R * sqrt(rescaleFactor)

    nargout <= 1 && return Q
    nargout == 2 && return (Q, R)
    return (Q, R, E)
end

"""
    restrict(f::BndFun, s)

Port of @bndfun/restrict.m: restrict `f` to the subinterval `s = [s1, s2]`;
if `s` has more than two entries a vector of BNDFUNs on the subintervals is
returned (MATLAB cell output).
"""
function restrict(f::BndFun, s)
    # Deal with empty case:
    if isempty(f)
        return f
    end
    s = Float64.(vec(collect(s)))

    # Check if s is actually a subinterval:
    hs = (f.domain[2] - f.domain[1]) * eps()  # Some wiggle room.
    if s[1] < f.domain[1]
        if abs(s[1] - f.domain[1]) < hs
            s[1] = f.domain[1]
        else
            cheb_error("CHEBFUN:BNDFUN:restrict:badInterval", "Not a valid interval.")
        end
    end
    if s[end] > f.domain[2]
        if abs(s[end] - f.domain[2]) < hs
            s[end] = f.domain[2]
        else
            cheb_error("CHEBFUN:BNDFUN:restrict:badInterval", "Not a valid interval.")
        end
    end
    if any(Base.diff(s) .<= 0)
        cheb_error("CHEBFUN:BNDFUN:restrict:badInterval", "Not a valid interval.")
    end
    if length(s) == 2 && all(s .== f.domain)
        # Nothing to do here!
        return f
    end

    # Compute the breaks in [-1,1] space and restrict the onefun:
    t = f.mapping.Inv(s)
    restrictedOnefuns = restrict(f.onefun, t)

    # Update the domain and mapping fields:
    if length(s) == 2
        return BndFun(s, createMap(BndFun, s), restrictedOnefuns)
    end
    g = Vector{BndFun}(undef, length(s) - 1)
    for k in 1:(length(s) - 1)
        sk = s[k:k+1]
        g[k] = BndFun(sk, createMap(BndFun, sk), restrictedOnefuns[k])
    end
    return g
end

"""
    sum(f::BndFun, dim=1)

Port of @bndfun/sum.m: definite integral of `f` over its domain (`dim = 1`,
a 1 x m row) or the sum of the columns of `f` (`dim = 2`, a BNDFUN).
"""
function sum(f::BndFun, dim::Integer = 1)
    if dim == 2
        f = copy(f)
        f.onefun = sum(f.onefun, dim)
        return f
    end
    # Rescaling factor is the derivative of the forward map:
    rescaleFactor = 0.5 * (f.domain[2] - f.domain[1])
    # Assumes onefun.sum returns the integral over [-1, 1]:
    return sum(f.onefun) * rescaleFactor
end

# ------------------------------------------------------------- conv ---------
"""
    h = conv(f::BndFun, g::BndFun)

Port of @bndfun/conv.m (Hale & Townsend, "An algorithm for the convolution of
Legendre series", SISC, 2014): the convolution of two BNDFUNs.  Returns a
vector of BNDFUNs on consecutive subintervals of `[a + c, b + d]` (MATLAB
cell output).
"""
function conv(f::BndFun, g::BndFun)
    # Return empty for an empty input:
    if isempty(f) || isempty(g)
        return bndfun()
    end

    # Extract the domain:
    a = f.domain[1]
    b = f.domain[2]
    c = g.domain[1]
    d = g.domain[2]

    # Ensure that g is the larger of the two:
    if (b - a) > (d - c)
        return conv(g, f)
    end

    M = length(f)                                 # Length of F
    N = length(g)                                 # Length of g
    numPatches = floor(Int, (d - c) / (b - a))    # Number of patches required
    x = chebpts(N, [b + c, a + d], 1)             # Chebyshev grid for interior piece
    x = vec(collect(x))
    y = 0 .* x                                    # Initialise values in interior
    map = (x, a, b) -> (x .- a) ./ (b - a) .- (b .- x) ./ (b - a)  # [a, b] --> [-1, 1]

    # Decide which algorithm to use:
    coeffsConvCost = numPatches * ((M + N) * N)
    quadConvCost = (M + N)^3
    if numPatches > 1 && coeffsConvCost > quadConvCost
        # Use quadrature for the interior piece:
        h_left = conv(f, restrict(g, c .+ [0, b - a]))      # Left triangle
        h_right = conv(f, restrict(g, d .- [b - a, 0]))     # Right triangle
        lp = legpts(ceil(Int, (M + N + 5) / 2), [a, b]; nargout = 2)   # Legendre grid
        t = vec(lp[1])
        w = vec(lp[2])
        tt = repeat(permutedims(t), length(x), 1)           # meshgrid(t, x)
        xx = repeat(x, 1, length(t))
        ft = feval(f, t)                                    # Evaluate f
        gxmt = feval(g, xx .- tt)                           #    and g (expensive)
        y = gxmt * (w .* ft)                                # Compute integral
        y = vals2coeffs(ChebTech1, y)                       # Convert values to coeffs
        ay = abs.(y)
        my = mmax(ay)
        loc = findlast(vec(ay .> 10 * eps() * my))
        loc = loc === nothing ? 1 : max(loc, 1)             # Deal with case when y = 0
        y = y[1:loc, :]
        data = MStruct(domain = [b + c, a + d])
        h_mid = bndfun(ValsCoeffs(nothing, y), data)        # Make h_mid from coeffs
        h = [h_left[1], h_mid, h_right[end]]                # Combine three pieces
        return _bndfun_fixMaps(h)                           # Ensure domain ends match
    end

    # Convert f to Legendre coefficients:
    f_cheb = get(f, :coeffs)
    af = abs.(f_cheb)
    mf = mmax(af)
    loc = findlast(vec(af .> 10 * eps() * mf))
    if loc === nothing
        loc = 1
    end
    f_cheb = f_cheb[1:loc, :]
    f_leg = vec(cheb2leg(f_cheb))                 # Legendre coefficients of f

    # Restrict g:
    doms = c .+ (b - a) .* collect(0:numPatches)
    g_restricted = restrict(g, doms)
    if !(g_restricted isa AbstractVector)
        g_restricted = [g_restricted]
    end

    local hLegL, hLegR, h_left
    for k in 1:numPatches
        dk = doms[[k, k + 1]]
        dk_left = a + dk[1]
        dk_mid = a + dk[2]
        dk_right = b + dk[2]

        gk = g_restricted[k]                             # g on this subdomain
        gk = simplify(gk)                                # Simplify for efficiency
        gk_leg = vec(cheb2leg(get(gk, :coeffs)))         # Legendre coefficients
        hLegL, hLegR = _bndfun_easyConv(f_leg, gk_leg)   # Convolution on this domain

        # Evaluate the left triangle:
        ind = (dk_left .<= x) .& (x .< dk_mid)
        if k == 1
            hLegLc = leg2cheb(hLegL)                     # Cheb. coeffs of left tri.
            data = MStruct(domain = [dk_left, dk_mid])
            h_left = bndfun(ValsCoeffs(nothing, hLegLc), data)
        else
            z = map(x[ind], dk_left, dk_mid)             # Map grid points to [-1, 1]
            tmp = _bndfun_clenshawLegendre(z, hLegL)     # Evaluate via recurrence
            y[ind] = y[ind] .+ tmp                       # Append
        end

        # Evaluate the right triangle:
        if k < numPatches
            ind = (dk_mid .<= x) .& (x .< dk_right)
            z = map(x[ind], dk_mid, dk_right)
            tmp = _bndfun_clenshawLegendre(z, hLegR)
            y[ind] = y[ind] .+ tmp
        end
    end

    if abs((b - a) - (d - c)) < 10 * eps(mnorm([a, b, c, d], Inf))
        # The final right triangle is the last piece:
        hLegRc = leg2cheb(hLegR)                          # Cheb coeffs of right tri.
        data = MStruct(domain = d .+ [a, b])
        h_right = bndfun(ValsCoeffs(nothing, hLegRc), data)
        h_mid = bndfun()
    else
        # Deal with the remaining (non-square) region:
        finishLocation = a + c + numPatches * (b - a)    # Where patches got to.

        # Compute the remaining right triangle:
        gk = restrict(g, d .- [b - a, 0])                # g on appropriate domain
        gk = simplify(gk)                                # Simplify for efficiency
        gk_leg = vec(cheb2leg(get(gk, :coeffs)))         # Legendre coeffs
        hLegL, hLegR = _bndfun_easyConv(f_leg, gk_leg)   # Conv on A and B
        hLegRc = leg2cheb(hLegR)                         # Cheb coeffs on A
        data = MStruct(domain = [d + a, d + b])
        h_right = bndfun(ValsCoeffs(nothing, hLegRc), data)

        # Remainder piece (between fl and d+a):
        remainderWidth = d + a - finishLocation
        domfk = b .+ [-remainderWidth, 0]                # Domain of fk
        domfk[1] = max(domfk[1], f.domain[1])            # Ensure domfk is a
        domfk[end] = min(domfk[end], f.domain[end])      #  valid subdomain
        domgk = [finishLocation, d + a] .- b             # Domain of gk
        domgk[1] = max(domgk[1], g.domain[1])            # Ensure domgk is a
        domgk[end] = min(domgk[end], g.domain[end])      #  valid subdomain
        if max(domfk[2] - domfk[1], domgk[2] - domgk[1]) > eps()
            ind = finishLocation .<= x                   # Discard D and E
            z = map(x[ind], d - b + 2 * a, d + a)        # Map grid to [-1, 1]
            tmp = _bndfun_clenshawLegendre(z, hLegL)     # Evaluate via recurrence
            y[ind] = tmp                                 # Store

            fk = restrict(f, domfk)                      # Restrict f
            fk = simplify(fk)                            # Simplify f
            fk_leg = vec(cheb2leg(get(fk, :coeffs)))     # Legendre coeffs
            gk = restrict(g, domgk)                      # Restrict g
            gk = simplify(gk)                            # Simplify g
            gk_leg = vec(cheb2leg(get(gk, :coeffs)))     # Legendre coeffs
            _, hLegR2 = _bndfun_easyConv(fk_leg, gk_leg) # Conv
            z = map(x[ind], finishLocation, d + a)       # Map to [-1, 1]
            tmp = _bndfun_clenshawLegendre(z, hLegR2)    # Eval via recurrence
            y[ind] = y[ind] .+ tmp .* remainderWidth ./ (b - a)  # Scale and append
        end

        # Convert values to coeffs (we don't want to construct these
        # pieces as the convolution is defined only on the interior):
        y = vals2coeffs(ChebTech1, y)
        data = MStruct(domain = [b + c, a + d])
        h_mid = bndfun(ValsCoeffs(nothing, y), data)
    end

    # Scale and put the pieces together:
    if isempty(h_mid)
        h = [(h_left * (b - a)) / 2, (h_right * (b - a)) / 2]
    else
        h = [(h_left * (b - a)) / 2, (h_mid * (b - a)) / 2, (h_right * (b - a)) / 2]
    end

    # Ensure the domains match exactly:
    return _bndfun_fixMaps(h)
end

# Ensure the domain ends of consecutive pieces match exactly.
function _bndfun_fixMaps(h)
    h = collect(h)
    for n in 2:length(h)
        end_left = h[n-1].domain[end]
        end_right = h[n].domain[1]
        if end_left != end_right
            hs_left = mnorm(h[n-1].domain, Inf)   # hscale for left piece.
            hs_right = mnorm(h[n].domain, Inf)    # hscale for right piece.
            if abs(end_left - end_right) < 2 * eps() * max(hs_left, hs_right)
                new_end = (end_left + end_right) / 2
                h[n-1] = changeMap(h[n-1], [h[n-1].domain[1], new_end])
                h[n] = changeMap(h[n], [new_end, h[n].domain[end]])
            else
                cheb_error("CHEBFUN:BNDFUN:conv:nonConsecutive",
                           "Pieces do not belong to consecutive subintervals.")
            end
        end
    end
    return h
end

# Convolution of two Legendre series on [-1, 1] (left and right triangles):
# the Chebyshev coefficients of the left and right pieces.
function _bndfun_easyConv(alpha, beta)
    alpha = collect(alpha)
    beta = collect(beta)
    # Ensure that alpha is the longer of the two:
    if length(beta) > length(alpha)
        alpha, beta = beta, alpha
    end

    # Pad alpha to the length of the result:
    MN = length(alpha) + length(beta)
    alpha = [alpha; zeros(eltype(alpha), MN - length(alpha))]

    # Matrix for the recurrence (MATLAB spdiags(e, -1:1, MN, MN)):
    e1 = [1.0; 1 ./ (2 .* (1:(MN-1)) .+ 1)]
    e2 = [1.0; zeros(MN - 1)]
    e3 = -1 ./ (2 .* (0:MN-1) .+ 1)
    S = spdiagm(MN, MN, -1 => e1[1:MN-1], 0 => e2, 1 => e3[2:MN])

    gammaL = _bndfun_easyConv_rec(S, alpha, beta, -1)   # Chebyshev coeffs for the left piece
    S[1, 1] = -1                                         # Update S
    gammaR = _bndfun_easyConv_rec(S, -alpha, beta, 1)   # Chebyshev coeffs for the right piece
    return gammaL, gammaR
end

# The recurrence of easyConv.
function _bndfun_easyConv_rec(S, alpha, beta, sgn)
    N = length(beta)
    scl = 1 ./ (2 .* (1:N) .- 1)
    scl[2:2:end] = -scl[2:2:end]

    # First column of B:
    vNew = S * alpha
    v = vNew
    gamma = beta[1] .* vNew
    beta_scl = scl .* beta
    beta_scl[1] = 0
    gamma[1] = gamma[1] + transpose(vNew[1:N]) * beta_scl

    # The scalar case is now done:
    if length(beta) == 1
        return gamma
    end

    # Second column of B:
    vNew = S * v .+ sgn .* v
    vOld = v
    v = vNew
    vNew = copy(vNew)
    vNew[1] = 0
    gamma = gamma .+ beta[2] .* vNew
    beta_scl = -beta_scl .* ((2 - 0.5) / (2 - 1.5))
    beta_scl[2] = 0
    gamma[2] = gamma[2] + transpose(vNew[1:N]) * beta_scl

    # Loop over remaining columns using recurrence:
    for n in 3:N
        vNew = (2 * n - 3) .* (S * v) .+ vOld   # Recurrence
        vNew[1:n-1] .= 0                        # Zero terms
        gamma = gamma .+ vNew .* beta[n]        # Append to g
        beta_scl = -beta_scl .* ((n - 0.5) / (n - 1.5))
        beta_scl[n] = 0
        gamma[n] = gamma[n] + transpose(vNew[1:N]) * beta_scl
        vOld = v
        v = vNew
    end

    # Truncate output:
    ag = abs.(gamma)
    mg = mmax(ag)
    loc = findlast(ag .> eps() * mg)
    return gamma[1:(loc === nothing ? 0 : loc)]
end

# Clenshaw's algorithm for evaluating a Legendre series with coefficients
# ALPHA at X.
function _bndfun_clenshawLegendre(x, alpha)
    n = length(alpha)
    b_old = 0.0
    b_cur = 0.0
    for k in (n-1):-1:1
        b_new = alpha[k+1] .+ (2 * k + 1) / (k + 1) .* x .* b_cur .- (k + 1) / (k + 2) .* b_old
        b_old = b_cur
        b_cur = b_new
    end
    return alpha[1] .+ x .* b_cur .- 0.5 .* b_old
end
