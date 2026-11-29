# Ports of @chebfun/conv.m and circconv.m

"""
    h = conv(f::ChebFun, g::ChebFun, options...)

Convolution of CHEBFUN objects: `h(x) = integral f(t) g(x - t) dt`, defined on
`[a + c, b + d]` for `f` on `[a, b]` and `g` on `[c, d]`.  Piecewise and
array-valued inputs (quasimatrices) are supported; the domains must be
bounded.

Options (strings): `"same"` restricts the result to the domain of `f`;
`"full"` (default) gives the whole convolution; `"old"` uses the old,
slow, quadrature-based algorithm (also used for singular inputs);
`"valid"` is not supported.

The default algorithm (Hale & Townsend, "An algorithm for the convolution of
Legendre series", SISC, 2014) convolves the smooth pieces with `conv` of
BNDFUNs.
"""
function conv(f::AbstractChebfun, g::AbstractChebfun, varargin...)
    # Return empty for an empty input:
    F1 = _calc_first(f)
    G1 = _calc_first(g)

    # Check transpose state:
    if xor(F1.isTransposed, G1.isTransposed)
        cheb_error("CHEBFUN:CHEBFUN:conv:transposed", "CHEBFUN dimensions do not agree.")
    end
    transState = F1.isTransposed

    # Deal with array-valued inputs:
    nf = numColumns(f)
    ng = numColumns(g)
    if nf > 1 || ng > 1
        if nf == ng
            fc = mat2cell(f)
            gc = mat2cell(g)
            h = [conv(fc[k], gc[k], varargin...) for k in 1:nf]
        elseif nf == 1
            gc = mat2cell(g)
            h = [conv(f, gc[k], varargin...) for k in 1:ng]
        elseif ng == 1
            fc = mat2cell(f)
            h = [conv(fc[k], g, varargin...) for k in 1:nf]
        else
            cheb_error("CHEBFUN:CHEBFUN:conv:dimagree", "CHEBFUN dimensions must agree.")
        end
        if !transState
            return hcat(h...)
        else
            return vcat(h...)
        end
    end

    # Return empty for an empty input:
    if isempty(f) || isempty(g)
        return ChebFun()
    end

    # Parse inputs:
    oldMethod = false
    same = false
    for vk in varargin
        s = _calc_isstr(vk) ? _calc_str(vk) : ""
        if s == "old"
            oldMethod = true
        elseif s == "same"
            same = true
        elseif s == "full"
            # Default
        elseif s == "valid"
            cheb_error("CHEBFUN:CHEBFUN:conv:validFlag", "'valid' is not yet supported.")
        else
            cheb_error("CHEBFUN:CHEBFUN:conv:badInput", "Unknown input option $(vk).")
        end
    end

    # Warn about piecewise functions with many pieces:
    if (length(f.funs) + length(g.funs)) > 50
        cheb_warn("CHEBFUN:CHEBFUN:conv:piecewise",
                  "Convolving CHEBFUNs with many pieces can be very slow.\n" *
                  "Try calling MERGE() on the inputs before calling CONV().")
    end

    # Extract the domains of f and g:
    a, b = f.domain[1], f.domain[end]
    c, d = g.domain[1], g.domain[end]

    if any(isinf, [a, b, c, d])
        cheb_error("CHEBFUN:CHEBFUN:conv:bounded",
                   "CONV only supports CHEBFUN objects on bounded domains.")
    end

    if oldMethod || issing(f) || issing(g)
        # Call the old (slow) method:
        h = _conv_oldConv(f, g)
    else
        # Ensure that g is the signal (i.e., on the larger domain):
        if (b - a) > (d - c)
            return conv(g, f, varargin...)
        end

        # Initialize the output:
        h = chebfun(0, [a + c, b + d])
        # Deal with piecewise CHEBFUN objects by looping over each interval:
        for j in eachindex(f.funs)
            for k in eachindex(g.funs)
                # Compute the convolution of the jth and kth FUNs:
                hjk = conv(f.funs[j], g.funs[k])
                hjk = hjk isa AbstractVector ? hjk : [hjk]
                # Add to the result:
                h = _conv_myplus(h, chebfun(collect(Fun, hjk)))
            end
        end

        # Make sure the point values are correct:
        dom = h.domain
        intDom = dom[2:end-1]
        if !isempty(intDom)
            pv = Matrix{promote_type(eltype(h.pointValues), Float64)}(copy(h.pointValues))
            vl = _calc_colmat(feval(h, intDom, "left"))
            vr = _calc_colmat(feval(h, intDom, "right"))
            pv = Matrix{promote_type(eltype(pv), eltype(vl), eltype(vr))}(pv)
            pv[2:end-1, :] = (vl .+ vr) ./ 2
            h = copy(h)
            h.pointValues = pv
        end
    end

    if same
        h = restrict(h, [a, b])
    end

    # Transpose:
    if transState
        h = transpose(h)
    end

    # Simplify the result:
    return simplify(h)
end

# Add the chebfun g to the chebfun f on the subinterval domain(g) of
# domain(f):  h = f;  h{c, d} = f{c, d} + g.
function _conv_myplus(f, g)
    f, g = tweakDomain(f, g)
    c, d = g.domain[1], g.domain[end]
    fTmp = restrict(f, [c, d])
    hTmp = fTmp + g
    return defineInterval(f, [c, d], hTmp)
end

# The old method: construct the convolution by evaluating the convolution
# integral (MATLAB INTEGRAL) at each sample point.
function _conv_oldConv(f, g)
    # Find all breakpoints in the convolution:
    A = repeat(permutedims(f.domain), length(g.domain), 1)
    B = repeat(g.domain, 1, length(f.domain))
    dom = munique(vec(A .+ B))
    keep = trues(length(dom))
    dd = diff(dom)
    tol = 10 * eps() * maximum(abs.(dom[[1, end]]))
    keep[1:end-1] .= .!(dd .< tol)
    dom = dom[keep]
    dom = dom[.!isnan.(dom)]

    # Combine the domains, horizontal and vertical scales:
    hs = max(hscale(f), hscale(g))
    vs = 2 * max(_calc_vscale(f), _calc_vscale(g))

    # Set preferences:
    p = chebfunpref()
    p.splitting = false
    p.blowup = false
    p.techPrefs.extrapolate = true
    p.techPrefs.refinementFunction = "nested"
    p.techPrefs.sampleTest = false

    # Construct FUN objects:
    funs = Vector{Fun}(undef, length(dom) - 1)
    for k in 1:length(dom)-1
        data = MStruct()
        data.domain = dom[k:k+1]
        data.vscale = vs
        data.hscale = hs
        newFun = bndfun(VecOp(x -> _conv_convIntegral(x, f, g)), data, p)
        vs = max(mmaximum(vec(get(newFun, :vscale))), vs)
        funs[k] = newFun
    end

    # Construct the CHEBFUN:
    h = chebfun(funs)
    h = copy(h)
    h.isTransposed = f.isTransposed
    return h
end

function _conv_convIntegral(x, f, g)
    a = f.domain[1]
    b = f.domain[end]
    c = g.domain[1]
    d = g.domain[end]
    out = zeros(promote_type(eltype(f.pointValues), eltype(g.pointValues)), length(x))
    for k in eachindex(x)
        A = max(a, x[k] - d)
        B = min(b, x[k] - c)
        if A < B
            ends = munique([x[k] .- g.domain; f.domain])
            dom = [A; ends[(A .< ends) .& (ends .< B)]; B]
            for j in 1:length(dom)-1
                integrand = t -> feval_mat(f, t) .* feval_mat(g, x[k] .- t)
                out[k] += _conv_integral(integrand, dom[j], dom[j+1], 1e-15, 1e-15)
            end
        end
    end
    return out
end

# Adaptive Gauss-Kronrod (7, 15) quadrature with absolute and relative
# tolerances; replacement for MATLAB's INTEGRAL(F, A, B, 'AbsTol', AT,
# 'RelTol', RT) on a finite interval ([A, B] is first split into 10
# subintervals, as in MATLAB).  `fv` is vectorized: fv(t::Vector) -> values.
const _CONV_GK_X = [0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
    0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
    0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
    0.207784955007898467600689403773245, 0.0]
const _CONV_GK_WK = [0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
    0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
    0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
    0.204432940075298892414161999234649, 0.209482141084727828012999174891714]
const _CONV_GK_WG = [0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
    0.381830050505118944950369775488975, 0.417959183673469387755102040816327]

function _conv_gk(fv, a, b)
    c = (a + b) / 2
    h = (b - a) / 2
    xk = [c .- h .* _CONV_GK_X[1:7]; c; c .+ h .* reverse(_CONV_GK_X[1:7])]
    fx = vec(fv(xk))
    wk = [_CONV_GK_WK[1:7]; _CONV_GK_WK[8]; reverse(_CONV_GK_WK[1:7])]
    K = h * sum(wk .* fx)
    # Gauss nodes are the even-indexed Kronrod nodes (2, 4, ..., 14):
    wg = [_CONV_GK_WG[1:3]; _CONV_GK_WG[4]; reverse(_CONV_GK_WG[1:3])]
    G = h * sum(wg .* fx[2:2:14])
    return K, abs(K - G)
end

function _conv_integral(fv, a, b, AbsTol, RelTol)
    a == b && return 0.0
    # Initial subdivision into 10 subintervals:
    pts = collect(range(a, b; length = 11))
    ints = [(pts[i], pts[i+1]) for i in 1:10]
    vals = Any[]
    errs = Float64[]
    for (l, r) in ints
        q, e = _conv_gk(fv, l, r)
        push!(vals, q)
        push!(errs, e)
    end
    for iter in 1:650
        Q = sum(vals)
        E = sum(errs)
        tol = max(AbsTol, RelTol * abs(Q))
        if E <= tol
            return Q
        end
        # Bisect all subintervals whose error is too large relative to their
        # width:
        newints = Tuple{Float64,Float64}[]
        newvals = Any[]
        newerrs = Float64[]
        anysplit = false
        for i in eachindex(ints)
            l, r = ints[i]
            if errs[i] > tol * (r - l) / abs(b - a) && (r - l) > 100 * eps() * max(abs(l), abs(r), 1)
                m = (l + r) / 2
                for (ll, rr) in ((l, m), (m, r))
                    q, e = _conv_gk(fv, ll, rr)
                    push!(newints, (ll, rr))
                    push!(newvals, q)
                    push!(newerrs, e)
                end
                anysplit = true
            else
                push!(newints, (l, r))
                push!(newvals, vals[i])
                push!(newerrs, errs[i])
            end
        end
        anysplit || return Q
        ints, vals, errs = newints, newvals, newerrs
        length(ints) > 650 && return sum(vals)
    end
    return sum(vals)
end

"""
    h = circconv(f::ChebFun, g::ChebFun)

Circular convolution of two smooth periodic (trig-based) CHEBFUNs on the
same bounded domain `[a, b]`:  `h(x) = integral_a^b f(t) g(x - t) dt`, with
`g` extended periodically.
"""
function circconv(f::AbstractChebfun, g::AbstractChebfun)
    # Return empty for an empty input:
    if _calc_isempty(f) || _calc_isempty(g)
        return ChebFun()
    end

    # No support for quasimatrices:
    if numColumns(f) > 1 || numColumns(g) > 1
        cheb_error("CHEBFUN:circconv:quasi", "No support for array-valued CHEBFUN objects.")
    end

    # Check transpose state:
    if xor(_calc_first(f).isTransposed, _calc_first(g).isTransposed)
        cheb_error("CHEBFUN:circconv:transposed", "CHEBFUN dimensions do not agree.")
    end

    # No support for piecewise-smooth CHEBFUN objects:
    if length(f.funs) > 1 || length(g.funs) > 1
        cheb_error("CHEBFUN:circconv:pwsmooth",
                   "No support for piecewise-smooth CHEBFUN objects.")
    end

    # No support for Chebyshev-based CHEBFUN objects:
    if !(f.funs[1] isa ClassicFun && f.funs[1].onefun isa TrigTech) ||
       !(g.funs[1] isa ClassicFun && g.funs[1].onefun isa TrigTech)
        cheb_error("CHEBFUN:circconv:chebyshev",
                   "No support for Chebyshev-based CHEBFUN objects.")
    end

    # Extract the domains of f and g:
    a, b = f.domain[1], f.domain[end]
    c, d = g.domain[1], g.domain[end]

    # Check domains:
    if a != c || b != d
        cheb_error("CHEBFUN:circconv:domain", "Domains of f and g must match.")
    end
    if any(!isfinite, [a, b, c, d])
        cheb_error("CHEBFUN:circconv:unbnddomain", "Domains of f and g must be finite.")
    end

    # Call BNDFUN/CIRCCONV (which returns a ONEFUN on [-1, 1]):
    return chebfun(circconv(f.funs[1], g.funs[1]), f.domain)
end
