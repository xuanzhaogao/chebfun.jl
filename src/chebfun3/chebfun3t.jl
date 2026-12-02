# Port of @chebfun3t: functions on a cuboid represented by a full tensor of
# Chebyshev coefficients (the "tensor-product" counterpart of chebfun3).

# Static methods (identical to the chebfun3 ones).
"""Port of `chebfun3t.unfold` (see `unfold(ChebFun3, ...)`)."""
unfold(::Type{ChebFun3t}, T, rowDims, colDims = nothing) = unfold(ChebFun3, T, rowDims, colDims)
"""Port of `chebfun3t.fold` (see `fold(ChebFun3, ...)`)."""
fold(::Type{ChebFun3t}, A, sizeT, rowDims, colDims) = fold(ChebFun3, A, sizeT, rowDims, colDims)
"""Port of `chebfun3t.txm` (see `txm(ChebFun3, ...)`)."""
txm(::Type{ChebFun3t}, T, A, k::Integer) = txm(ChebFun3, T, A, k)
"""Port of `chebfun3t.vals2coeffs` (see `vals2coeffs(ChebFun3, ...)`)."""
vals2coeffs(::Type{ChebFun3t}, V) = vals2coeffs(ChebFun3, V)
"""Port of `chebfun3t.coeffs2vals` (see `coeffs2vals(ChebFun3, ...)`)."""
coeffs2vals(::Type{ChebFun3t}, C) = coeffs2vals(ChebFun3, C)

# --------------------------------------------------------- constructor ------
"""
    f = chebfun3t(op)
    f = chebfun3t(op, [a, b, c, d, e, g])
    f = chebfun3t(op, dom, "trig")
    f = chebfun3t(op, "eps", ep, dom)

Construct a ChebFun3t (port of the MATLAB `chebfun3t` constructor): a full
tensor-product Chebyshev approximation of a function of three variables
(evaluated pointwise; a VecOp is called on whole arrays).
"""
function chebfun3t(varargin...)
    if isempty(varargin) || _c3isemptyarg(varargin[1])
        return ChebFun3t()
    end
    return _chebfun3t_constructor(ChebFun3t(), varargin...)
end

function _chebfun3t_constructor(f::ChebFun3t, op, varargin...)
    op, dom, pref, vectorize = _chebfun3t_parseInputs(op, varargin...)
    f = copy(f)
    tech = pref.tech
    tpref = techPref(tech)
    grid = Int(tpref.minSamples)
    maxSample = 363
    pseudoLevel = pref.cheb3Prefs.chebfun3eps
    prefStruct = pref.cheb2Prefs
    passSampleTest = prefStruct.sampleTest

    xx, yy, zz = _c3ndgrid(dom[1:2], dom[3:4], dom[5:6])
    A = _c3evalop(op, xx, yy, zz)
    if A isa Number || length(A) == 1
        op0 = op
        op = VecOp((x, y, z) -> _c3evalop(op0, x, y, z) .+ 0 .* x .+ 0 .* y .+ 0 .* z)
    end

    isHappy = false
    m = grid; n = grid; p = grid
    F = nothing
    coeffs3D = nothing
    i = 0
    for ii in 1:10
        i = ii
        out = tensorGrid(tech, [m, n, p], dom)
        xx = out[1]; yy = out[2]; zz = out[3]
        F = _c3as3(_c3evalop(op, xx, yy, zz))
        vscale_ = mmaximum(vec(abs.(F)))
        if isinf(vscale_)
            cheb_error("CHEBFUN:CHEBFUN3T:constructor:inf", "Function returned INF when evaluated")
        elseif any(isnan, F)
            cheb_error("CHEBFUN:CHEBFUN3T:constructor:nan", "Function returned NaN when evaluated")
        end
        coeffs3D = vals2coeffs(ChebFun3t, F)
        isHappyX, isHappyY, isHappyZ, cutoffX2, cutoffY2, cutoffZ2 =
            _chebfun3t_happinessCheck3D(coeffs3D, pref)
        isHappy = isHappyX && isHappyY && isHappyZ
        m2 = m; n2 = n; p2 = p
        while !isHappy
            if !isHappyX && !isHappyY && !isHappyZ
                break
            end
            if !isHappyX
                m2 = _chebfun3t_gridRefinePhase2(m2, pref)
            end
            if !isHappyY
                n2 = _chebfun3t_gridRefinePhase2(n2, pref)
            end
            if !isHappyZ
                p2 = _chebfun3t_gridRefinePhase2(p2, pref)
            end
            out = tensorGrid(tech, [m2, n2, p2], dom)
            xx = out[1]; yy = out[2]; zz = out[3]
            F = _c3as3(_c3evalop(op, xx, yy, zz))
            coeffs3D = vals2coeffs(ChebFun3t, F)
            isHappyX, isHappyY, isHappyZ, cutoffX2, cutoffY2, cutoffZ2 =
                _chebfun3t_happinessCheck3D(coeffs3D, pref)
            isHappy = isHappyX && isHappyY && isHappyZ
        end
        if isHappy
            coeffs3D = coeffs3D[1:cutoffX2, 1:cutoffY2, 1:cutoffZ2]
            f.coeffs = coeffs3D
            f.vscale = mmaximum(vec(abs.(F)))
            f.domain = dom
            if passSampleTest
                tol2 = _chebfun3t_getTol3D(xx, yy, zz, F, maximum(size(xx)), dom, pseudoLevel)
                pass = sampleTest(f, op, tol2, vectorize)
                if pass # :)
                    break
                end
            end
        end
        m = _chebfun3t_gridRefinePhase1(m)
        n = _chebfun3t_gridRefinePhase1(n)
        p = _chebfun3t_gridRefinePhase1(p)
    end
    if i == 10 && !isHappy
        cheb_warn("CHEBFUN:CHEBFUN3T:constructor:notResolved",
                  "Unresolved with maximum CHEBFUN3T length: $(maxSample).")
        f.coeffs = coeffs3D
        f.vscale = mmaximum(vec(abs.(F)))
        f.domain = dom
    end
    return f
end

function _chebfun3t_sumrows(A::AbstractMatrix)
    m, n = size(A)
    m == 1 && return fill(msum(A), 1, 1)
    # Single-thread R2025a switches to 1024-column partial sums at
    # 2048 columns, or above 20000 entries with at least 16 rows.
    if n >= 2048 || (m >= 16 && length(A) > 20000 && n > 1024)
        sums = zeros(eltype(A), m, 1)
        for j in 1:1024:n
            sums .+= msum(view(A, :, j:min(j+1023, n)), 2)
        end
        return sums
    end
    return msum(A, 2)
end

function _chebfun3t_happinessCheck3D(simple_3D_coeffs, pref)
    absCoeffs = abs.(simple_3D_coeffs)
    colChebtech = _chebfun3t_sumrows(unfold(ChebFun3t, absCoeffs, 1))
    fCol = chebtech2(ValsCoeffs(nothing, colChebtech))
    isHappyX, cutoffX2 = happinessCheck(fCol, nothing, nothing, nothing, pref)
    rowChebtech = _chebfun3t_sumrows(unfold(ChebFun3t, absCoeffs, 2))
    fRow = chebtech2(ValsCoeffs(nothing, rowChebtech))
    isHappyY, cutoffY2 = happinessCheck(fRow, nothing, nothing, nothing, pref)
    tubeChebtech = _chebfun3t_sumrows(unfold(ChebFun3t, absCoeffs, 3))
    fTube = chebtech2(ValsCoeffs(nothing, tubeChebtech))
    isHappyZ, cutoffZ2 = happinessCheck(fTube, nothing, nothing, nothing, pref)
    return isHappyX, isHappyY, isHappyZ, Int(cutoffX2), Int(cutoffY2), Int(cutoffZ2)
end

_chebfun3t_gridRefinePhase1(grid) = floor(Int, mpower(sqrt(2), floor(2 * log2(grid)) + 1)) + 1

function _chebfun3t_gridRefinePhase2(grid, pref)
    tech = pref.tech
    if tech === ChebTech2
        return 2 * grid - 1
    elseif tech === TrigTech
        return Int(mpower(2.0, floor(log2(grid) + 1)))
    elseif tech === ChebTech1
        return 3 * grid
    end
    cheb_error("CHEBFUN:CHEBFUN3:constructor:gridRefinePhase2:techType",
               "Technology is unrecognized.")
end

function _chebfun3t_getTol3D(xx, yy, zz, vals, grid, dom, pseudoLevel)
    m, n, p = size(vals)
    df_dx = diff(vals[:, 1:n-1, 1:p-1]; dims = 1) ./ diff(xx[:, 1:n-1, 1:p-1]; dims = 1)
    df_dy = diff(vals[1:m-1, :, 1:p-1]; dims = 2) ./ diff(yy[1:m-1, :, 1:p-1]; dims = 2)
    df_dz = diff(vals[1:m-1, 1:n-1, :]; dims = 3) ./ diff(zz[1:m-1, 1:n-1, :]; dims = 3)
    J = mmax(mmax(abs.(df_dx), abs.(df_dy)), abs.(df_dz))
    Jac_norm = mmaximum(vec(J))   # An approximation for the norm of the Jacobian.
    vscale_ = mmaximum(vec(abs.(vals)))
    return mpower(Float64(grid), 4 / 5) * maximum(abs.(dom)) * max(Jac_norm, vscale_) * pseudoLevel
end

function _chebfun3t_parseInputs(op, varargin...)
    vectorize = false
    pref = chebfunpref()
    if op isa AbstractString
        op = _chebfun3_str2op(op)
    end
    nargin = 1 + length(varargin)
    v = varargin
    trig(a) = _c3streq(a, ("trig", "periodic"))
    epsf(a) = _c3streq(a, "eps")
    d6 = [-1.0, 1.0, -1.0, 1.0, -1.0, 1.0]
    tofd(a) = Float64.(vec(collect(a)))
    if nargin == 1
        dom = d6
    elseif nargin == 2 && !trig(v[1])
        dom = tofd(v[1])
    elseif nargin == 2 && trig(v[1])
        pref.tech = TrigTech
        dom = d6
    elseif nargin == 3 && trig(v[2])
        dom = tofd(v[1])
        pref.tech = TrigTech
    elseif nargin == 3 && trig(v[1])
        pref.tech = TrigTech
        dom = tofd(v[3])
    elseif nargin == 3 && epsf(v[1])
        pref.chebfuneps = v[2]
        dom = d6
    elseif nargin == 4 && epsf(v[1]) && trig(v[3])
        pref.tech = TrigTech
        pref.chebfuneps = v[3]
        dom = d6
    elseif nargin == 4 && epsf(v[2]) && trig(v[1])
        pref.tech = TrigTech
        pref.chebfuneps = v[3]
        dom = d6
    elseif nargin == 4 && epsf(v[2]) && !trig(v[1])
        pref.chebfuneps = v[3]
        dom = tofd(v[1])
    elseif nargin == 4 && epsf(v[1]) && !trig(v[3])
        pref.chebfuneps = v[2]
        dom = tofd(v[3])
    elseif nargin == 5 && trig(v[2]) && epsf(v[3])
        dom = tofd(v[1])
        pref.tech = TrigTech
        pref.chebfuneps = v[4]
    elseif nargin == 5 && epsf(v[2]) && trig(v[4])
        dom = tofd(v[1])
        pref.chebfuneps = v[3]
        pref.tech = TrigTech
    elseif nargin == 5 && trig(v[1]) && epsf(v[2])
        pref.tech = TrigTech
        pref.chebfuneps = v[3]
        dom = tofd(v[4])
    elseif nargin == 5 && trig(v[1]) && epsf(v[3])
        pref.tech = TrigTech
        dom = tofd(v[2])
        pref.chebfuneps = v[4]
    elseif nargin == 5 && trig(v[4]) && epsf(v[1])
        pref.chebfuneps = v[2]
        dom = tofd(v[3])
        pref.tech = TrigTech
    elseif nargin == 5 && trig(v[3]) && epsf(v[1])
        pref.chebfuneps = v[2]
        pref.tech = TrigTech
        dom = tofd(v[4])
    else
        cheb_error("CHEBFUN:CHEBFUN3T:constructor", "Domain not valid or fully determined.")
    end
    return op, dom, pref, vectorize
end

# ------------------------------------------------------------ sampleTest ----
"""
    pass = sampleTest(f::ChebFun3t, sampleOP, tol, flag)

Port of @chebfun3t/sampleTest.m: compare `f` with `sampleOP` at 30 Halton
points (pass if the error is below `100*tol`).
"""
function sampleTest(f::ChebFun3t, sampleOP, tol, flag = 0)
    dom = f.domain
    n = 30
    xeval, yeval, zeval = _chebfun3_halton(n, dom)
    vFun = feval(f, xeval, yeval, zeval)
    vOp = _c3evalop(sampleOP, xeval, yeval, zeval)
    return !(mmaximum(vec(abs.(vOp .- vFun))) > 100 * tol)
end

# --------------------------------------------------------------- feval ------
"""
    vals = feval(f::ChebFun3t, x, y, z)    /  f(x, y, z)

Port of @chebfun3t/feval.m: evaluate at vectors (or scalars) of points, or
at 3D grids from `ndgrid` / `meshgrid`.
"""
function feval(f::ChebFun3t, xx, yy, zz)
    dom = f.domain
    if !(dom[1] == -1 && dom[2] == 1)
        linMap1 = createMap(BndFun, dom[1:2])
        xx = linMap1.Inv.(xx)
    end
    if !(dom[3] == -1 && dom[4] == 1)
        linMap2 = createMap(BndFun, dom[3:4])
        yy = linMap2.Inv.(yy)
    end
    if !(dom[5] == -1 && dom[6] == 1)
        linMap3 = createMap(BndFun, dom[5:6])
        zz = linMap3.Inv.(zz)
    end
    scalarIn = xx isa Number
    xa = scalarIn ? fill(xx, 1, 1) : xx
    ya = yy isa Number ? fill(yy, 1, 1) : yy
    za = zz isa Number ? fill(zz, 1, 1) : zz
    M, N, P = size(f.coeffs)
    C = _c3as3(f.coeffs)
    if _c3ndims(xa) == 2
        n1 = size(xa, 1)
        Vmx = clenshaw(xa[:, 1], Matrix{Float64}(I, M, M))
        Vny = clenshaw(ya[:, 1], Matrix{Float64}(I, N, N))
        Vpz = clenshaw(za[:, 1], Matrix{Float64}(I, P, P))
        T = promote_type(eltype(C), Float64)
        vals3D = zeros(T, n1)
        for i in 1:n1
            Ci = _c3squeeze2(txm(ChebFun3t, C, Vpz[i:i, :], 3))
            vals3D[i] = (Vmx[i:i, :] * (Ci * transpose(Vny[i:i, :])))[1]
        end
        scalarIn && return vals3D[1]
        return xx isa AbstractVector ? vals3D : reshape(vals3D, :, 1)
    end
    xa = _c3as3(xa); ya = _c3as3(ya); za = _c3as3(za)
    n = size(xa)
    c(A, B) = all(A .- B .== 0)
    if c(xa, xa[:, 1:1, 1:1]) && c(ya, ya[1:1, :, 1:1]) && c(za, za[1:1, 1:1, :])
        Vmx = clenshaw(xa[:, 1, 1], Matrix{Float64}(I, M, M))
        Vny = clenshaw(ya[1, :, 1], Matrix{Float64}(I, N, N))
        Vpz = clenshaw(za[1, 1, :], Matrix{Float64}(I, P, P))
        return _c3as3(txm(ChebFun3t, txm(ChebFun3t, txm(ChebFun3t, C, Vpz, 3), Vny, 2), Vmx, 1))
    elseif c(xa, xa[1:1, :, 1:1]) && c(ya, ya[:, 1:1, 1:1]) && c(za, za[1:1, 1:1, :])
        Vmx = clenshaw(xa[1, :, 1], Matrix{Float64}(I, M, M))
        Vny = clenshaw(ya[:, 1, 1], Matrix{Float64}(I, N, N))
        Vpz = clenshaw(za[1, 1, :], Matrix{Float64}(I, P, P))
        vals3D = _c3as3(txm(ChebFun3t, txm(ChebFun3t, txm(ChebFun3t, C, Vpz, 3), Vny, 2), Vmx, 1))
        return permutedims(vals3D, (2, 1, 3))
    end
    xx1 = permutedims(unfold(ChebFun3t, xa, 1))
    yy1 = permutedims(unfold(ChebFun3t, ya, 1))
    zz1 = permutedims(unfold(ChebFun3t, za, 1))
    fevalNew = reduce(hcat, [vec(feval(f, xx1[:, i], yy1[:, i], zz1[:, i])) for i in 1:n[1]])
    return reshape(permutedims(fevalNew), n[1], n[2], n[3])
end
(f::ChebFun3t)(x, y, z) = feval(f, x, y, z)

"""Port of @chebfun3t/subsref.m: `f(x, y, z)` and `f.prop`."""
function subsref(f::ChebFun3t, typ::AbstractString, idx...)
    if typ == "()"
        return feval(f, idx[1], idx[2], idx[3])
    elseif typ == "."
        return get(f, idx[1])
    end
    cheb_error("CHEBFUN:CHEBFUN3T:subsref:type", "Unknown subsref type.")
end

"""Port of @chebfun3t/get.m: "coeffs", "vscale" or "domain"."""
function get(f::ChebFun3t, propName::Union{AbstractString,Symbol})
    p = String(propName)
    p == "coeffs" && return f.coeffs
    p == "vscale" && return f.vscale
    p == "domain" && return f.domain
    cheb_error("CHEBFUN:CHEBFUN3T:get:propName", "$(p) is not a valid CHEBFUN3T property.")
end

# -------------------------------------------------------------- queries -----
"""Port of @chebfun3t/isempty.m."""
Base.isempty(f::ChebFun3t) = isempty(f.coeffs) && isempty(f.domain)

"""
    n = length(f::ChebFun3t)
    m, n, p = length(f::ChebFun3t; nargout = 3)

Port of @chebfun3t/length.m: the size of the coefficient tensor.
"""
function Base.length(f::ChebFun3t; nargout::Int = 1)
    if isempty(f)
        return nargout <= 1 ? Int[] : (Int[], Int[], Int[])
    end
    m, n, p = size(f.coeffs)
    nargout <= 1 && return max(m, n, p)
    return m, n, p
end

"""Port of @chebfun3t/ndf.m: number of coefficients."""
ndf(f::ChebFun3t) = isempty(f) ? 0 : length(f.coeffs)

"""Port of @chebfun3t/domainCheck.m."""
function domainCheck(f::ChebFun3t, g::ChebFun3t)
    if isempty(f) && isempty(g)
        return true
    elseif xor(isempty(f), isempty(g))
        return false
    end
    hscale = max(norm(f.domain, Inf), norm(g.domain, Inf))
    return all(abs.(f.domain .- g.domain) .< 1e-15 * hscale)
end

"""Port of @chebfun3t/vertscale.m: max of |f| on a Chebyshev grid."""
function vertscale(f::ChebFun3t)
    isempty(f) && return 0.0
    m, n, p = length(f; nargout = 3)
    m = min(max(m, 9), 41)
    n = min(max(n, 9), 41)
    p = min(max(p, 9), 41) # cannot afford to go over 41 x 41 x 41.
    dom = f.domain
    x = chebpts(m, dom[1:2])
    y = chebpts(n, dom[3:4])
    z = chebpts(p, dom[5:6])
    xx, yy, zz = _c3ndgrid(x, y, z)
    vals = feval(f, xx, yy, zz)
    return mmaximum(vec(abs.(vals)))
end
vscale(f::ChebFun3t) = f.vscale

"""
    I = sum3(f::ChebFun3t)

Port of @chebfun3t/sum3.m: definite integral over the domain.
"""
function sum3(f::ChebFun3t)
    isempty(f) && return Float64[]
    coeffs = _c3as3(f.coeffs)
    rescaleFactor = 0.5 * (f.domain[2] - f.domain[1])
    rescaleFactor = rescaleFactor * 0.5 * (f.domain[4] - f.domain[3])
    rescaleFactor = rescaleFactor * 0.5 * (f.domain[6] - f.domain[5])
    nx, ny, nz = size(coeffs)
    w(n) = 2 ./ (1 .- collect(0.0:2:n-1) .^ 2)
    I1 = zeros(eltype(coeffs), nx, ny)
    for i in 1:nx, j in 1:ny
        I1[i, j] = sum(coeffs[i, j, 1:2:nz] .* w(nz))
    end
    I2 = zeros(eltype(coeffs), nx)
    for i in 1:nx
        I2[i] = sum(I1[i, 1:2:ny] .* w(ny))
    end
    I = sum(I2[1:2:nx] .* w(nx))
    return I * rescaleFactor
end

"""
    norm(f::ChebFun3t)    (Frobenius / L2 norm)

Port of @chebfun3t/norm.m.
"""
function norm(f::ChebFun3t, p = "fro")
    isempty(f) && return Float64[]
    if _c3streq(p, "fro")
        return sqrt(sum3(power(f, 2)))
    end
    cheb_error("CHEBFUN:CHEBFUN3T:norm:norm", "CHEBFUN3T does not support this norm.")
end

"""
    absCoeffs, x, y, z = plotcoeffsData(f::ChebFun3t)

Data part of @chebfun3t/plotcoeffs.m: the indices and magnitudes of the
coefficients (zeros replaced as in MATLAB) (no graphics).
"""
function plotcoeffsData(f::ChebFun3t, varargin...)
    isempty(f) && return nothing
    absCoeffs = abs.(_c3as3(f.coeffs))
    vscl = f.vscale
    m, n, p = size(absCoeffs)
    x = vec([i for i in 1:m, j in 1:n, k in 1:p])
    y = vec([j for i in 1:m, j in 1:n, k in 1:p])
    z = vec([k for i in 1:m, j in 1:n, k in 1:p])
    if vscl > 0
        nz = absCoeffs[absCoeffs .!= 0]
        absCoeffs[absCoeffs .== 0] .= min(eps() * vscl, isempty(nz) ? Inf : minimum(nz))
    else
        absCoeffs = absCoeffs .+ eps()
    end
    return log10.(vec(absCoeffs)), x, y, z
end

function Base.show(io::IO, F::ChebFun3t)
    if isempty(F)
        print(io, "    empty chebfun3t")
        return
    end
    dom = F.domain
    m, n, p = size(F.coeffs)
    println(io, "   chebfun3t object ")
    println(io, "   coeffs: $m x $n x $p ")
    if all(floor.(dom) .== dom)
        d = Int.(dom)
        println(io, "   domain: [$(d[1]), $(d[2])] x [$(d[3]), $(d[4])] x [$(d[5]), $(d[6])]")
    else
        g(v) = @sprintf("%.3g", v)
        println(io, "   domain: [$(g(dom[1])), $(g(dom[2]))] x [$(g(dom[3])), $(g(dom[4]))] x [$(g(dom[5])), $(g(dom[6]))]")
    end
    print(io, "   vertical scale = ", @sprintf("%.2g", F.vscale))
end
Base.show(io::IO, ::MIME"text/plain", F::ChebFun3t) = show(io, F)

# ------------------------------------------------------------ arithmetic ----
"""
    plus(f, g)    (f + g)

Port of @chebfun3t/plus.m: add coefficient tensors (padding with zeros).
"""
function plus(f::ChebFun3t, g::ChebFun3t)
    (isempty(f) || isempty(g)) && return Float64[]
    if f.domain == g.domain
        fCoeffs = _c3as3(f.coeffs)
        gCoeffs = _c3as3(g.coeffs)
        nxF, nyF, nzF = size(fCoeffs)
        nxG, nyG, nzG = size(gCoeffs)
        T = promote_type(eltype(fCoeffs), eltype(gCoeffs))
        fNew = zeros(T, max(nxF, nxG), max(nyF, nyG), max(nzF, nzG))
        gNew = zeros(T, max(nxF, nxG), max(nyF, nyG), max(nzF, nzG))
        fNew[1:nxF, 1:nyF, 1:nzF] = fCoeffs
        gNew[1:nxG, 1:nyG, 1:nzG] = gCoeffs
        h = copy(f)
        h.coeffs = fNew .+ gNew
        h.vscale = vertscale(h)
        return h
    end
    cheb_error("CHEBFUN3T:plus", "Inputs are not defined on the same domain.")
end
function plus(f::ChebFun3t, g::Number)
    isempty(f) && return Float64[]
    h = copy(f)
    C = copy(_c3as3(f.coeffs))
    C = Array{promote_type(eltype(C), typeof(float(g)))}(C)
    C[1, 1, 1] = C[1, 1, 1] + g
    h.coeffs = C
    h.vscale = abs(f.vscale + g)
    return h
end
plus(g::Number, f::ChebFun3t) = plus(f, g)
"""Port of @chebfun3t/uminus.m."""
function uminus(F::ChebFun3t)
    F = copy(F)
    F.coeffs = -F.coeffs
    return F
end
"""Port of @chebfun3t/minus.m."""
minus(f::ChebFun3t, g::Union{ChebFun3t,Number}) = plus(f, uminus_c3t(g))
minus(f::Number, g::ChebFun3t) = plus(f, uminus(g))
uminus_c3t(g::Number) = -g
uminus_c3t(g::ChebFun3t) = uminus(g)

"""Port of @chebfun3t/times.m."""
function times(f::ChebFun3t, g::ChebFun3t)
    if domainCheck(f, g)
        ff = f; gg = g
        return chebfun3t(VecOp((x, y, z) -> feval(ff, x, y, z) .* feval(gg, x, y, z)), f.domain)
    end
    cheb_error("CHEBFUN:CHEBFUN3T:times:domain", "Inconsistent domains")
end
times(f::ChebFun3t, g::Number) = mtimes(f, g)
times(g::Number, f::ChebFun3t) = times(f, g)

"""Port of @chebfun3t/mtimes.m: multiplication by a scalar."""
function mtimes(f::ChebFun3t, g::Number)
    if g == 0
        return chebfun3t(VecOp((x, y, z) -> zeros(size(x))), f.domain)
    end
    h = copy(f)
    h.coeffs = h.coeffs .* g
    h.vscale = h.vscale * abs(g)
    return h
end
mtimes(g::Number, f::ChebFun3t) = mtimes(f, g)

"""Port of @chebfun3t/rdivide.m."""
function rdivide(f::ChebFun3t, g::ChebFun3t)
    (isempty(f) || isempty(g)) && return ChebFun3t()
    if !domainCheck(f, g)
        cheb_error("CHEBFUN:CHEBFUN3T:rdivide:domains", "Domains inconsistent.")
    end
    ff = f; gg = g
    return chebfun3t(VecOp((x, y, z) -> feval(ff, x, y, z) ./ feval(gg, x, y, z)), f.domain)
end
function rdivide(f::ChebFun3t, g::Number)
    isempty(f) && return ChebFun3t()
    if g == 0
        cheb_error("CHEBFUN:CHEBFUN3T:rdivide:divByZero", "Division by zero or near zero.")
    end
    return times(f, 1 / g)
end
function rdivide(f::Number, g::ChebFun3t)
    isempty(g) && return ChebFun3t()
    gg = g; c = f
    return chebfun3t(VecOp((x, y, z) -> c ./ feval(gg, x, y, z)), g.domain)
end
"""Port of @chebfun3t/ldivide.m."""
ldivide(f::ChebFun3t, g::Union{ChebFun3t,Number}) = rdivide(g, f)
ldivide(f::Number, g::ChebFun3t) = rdivide(g, f)
"""Port of @chebfun3t/mrdivide.m (division by a scalar)."""
mrdivide(f::ChebFun3t, g::Number) = rdivide(f, g)
"""Port of @chebfun3t/mldivide.m (division by a scalar)."""
function mldivide(f, g::ChebFun3t)
    isempty(g) && return g
    f isa Number || cheb_error("CHEBFUN:CHEBFUN3T:mldivide:nonScalar", "Division must be by a scalar.")
    return ldivide(f, g)
end

"""Port of @chebfun3t/power.m."""
function power(f::ChebFun3t, n::Number)
    isempty(f) && return ChebFun3t()
    ff = f; nn = n
    return chebfun3t(VecOp((x, y, z) -> mpower(feval(ff, x, y, z), nn)), f.domain)
end
function power(f::Number, n::ChebFun3t)
    isempty(n) && return ChebFun3t()
    c = f; nn = n
    return chebfun3t(VecOp((x, y, z) -> mpower.(c, feval(nn, x, y, z))), n.domain)
end
function power(f::ChebFun3t, n::ChebFun3t)
    (isempty(f) || isempty(n)) && return ChebFun3t()
    if !domainCheck(f, n)
        cheb_error("CHEBFUN:CHEBFUN3T:power:domain", "Domains must be the same")
    end
    ff = f; nn = n
    return chebfun3t(VecOp((x, y, z) -> mpower.(feval(ff, x, y, z), feval(nn, x, y, z))), f.domain)
end

for (fn, mf) in ((:exp, :mexp), (:sin, :(x -> sin.(x))), (:cos, :(x -> cos.(x))),
                 (:tan, :mtan), (:tand, :(x -> tand.(x))), (:tanh, :mtanh),
                 (:sinh, :msinh), (:cosh, :mcosh))
    @eval function Base.$fn(f::ChebFun3t)
        isempty(f) && return f
        ff = f
        op = VecOp((x, y, z) -> ($mf)(feval(ff, x, y, z)))   # Resample.
        return chebfun3t(op, f.domain)                       # Call constructor.
    end
end

Base.:+(f::ChebFun3t, g::Union{ChebFun3t,Number}) = plus(f, g)
Base.:+(f::Number, g::ChebFun3t) = plus(f, g)
Base.:-(f::ChebFun3t, g::Union{ChebFun3t,Number}) = minus(f, g)
Base.:-(f::Number, g::ChebFun3t) = minus(f, g)
Base.:-(f::ChebFun3t) = uminus(f)
Base.:*(f::ChebFun3t, g::Number) = mtimes(f, g)
Base.:*(f::Number, g::ChebFun3t) = mtimes(f, g)
Base.:/(f::ChebFun3t, g::Number) = mrdivide(f, g)
Base.:\(f::Number, g::ChebFun3t) = mldivide(f, g)
chebbroadcastable(::Type{ChebFun3t}) = true
Base.BroadcastStyle(::Type{ChebFun3t}) = ChebStyle()
Base.broadcastable(f::ChebFun3t) = f
