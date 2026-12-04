# Calculus of @chebfun3: sum.m, sum2.m, sum3.m, integral.m, integral2.m,
# integral3.m, cumsum.m, cumsum2.m, cumsum3.m, diff.m, diffx.m, diffy.m,
# diffz.m, mean.m, mean2.m, mean3.m, std.m, std2.m, std3.m, grad.m,
# gradient.m, normal.m, jacobian.m, laplacian.m, lap.m, biharmonic.m,
# biharm.m.

# sum of an (array-valued) ChebFun as a 1 x m row.
function _c3sumrow(F::ChebFun)
    s = sum(F)
    return s isa Number ? fill(s, 1, 1) : reshape(collect(s), 1, :)
end

# ------------------------------------------------------------------ sum -----
"""
    g = sum(f::ChebFun3)          (integral in x: a chebfun2 in (y, z))
    g = sum(f::ChebFun3, dim)     (dim = 1, 2 or 3)

Port of @chebfun3/sum.m: definite integral of `f` in one variable; the
result is a chebfun2 in the remaining two variables.
"""
function Base.sum(f::ChebFun3, dim::Integer = 1)
    isempty(f) && return Float64[]
    fCore, fCols, fRows, fTubes = tucker(f; nargout = 4)
    r1, r2, r3 = rank(f; nargout = 3)
    if dim == 1
        core2D = _c3squeeze(txm(ChebFun3, fCore, _c3sumrow(fCols), dim))
        if r2 == 1 || r3 == 1
            core2D = permutedims(core2D)
        end
        g = transpose(chebfun2(mtimes(mtimes(fRows, core2D), transpose(fTubes))))
        return simplify(g)
    elseif dim == 2
        core2D = _c3squeeze(txm(ChebFun3, fCore, _c3sumrow(fRows), dim))
        if r1 == 1
            core2D = permutedims(core2D)
        end
        g = transpose(chebfun2(mtimes(mtimes(fCols, core2D), transpose(fTubes))))
        return simplify(g)
    elseif dim == 3
        core2D = _c3squeeze(txm(ChebFun3, fCore, _c3sumrow(fTubes), dim))
        g = transpose(chebfun2(mtimes(mtimes(fCols, core2D), transpose(fRows))))
        return simplify(g)
    end
    cheb_error("CHEBFUN:CHEBFUN3:sum:dim", "The second input must be 1, 2, or 3.")
end
Base.sum(f::ChebFun3, dim::AbstractArray) = sum(f, Int(first(dim)))

"""
    g = sum2(f::ChebFun3)            (integral in x and y: a ChebFun in z)
    g = sum2(f::ChebFun3, dims)      (dims = [1, 2], [1, 3] or [2, 3])

Port of @chebfun3/sum2.m: definite integral of `f` in two variables.
"""
function sum2(f::ChebFun3, dims = [1, 2])
    isempty(f) && return Float64[]
    dim1 = dims[1]; dim2 = dims[2]
    if (dim1 == 1 && dim2 == 2) || (dim1 == 2 && dim2 == 1)
        core = _c3squeeze(txm(ChebFun3, txm(ChebFun3, f.core, _c3sumrow(f.cols), 1),
                              _c3sumrow(f.rows), 2))
        return simplify(mtimes(f.tubes, core))
    elseif (dim1 == 1 && dim2 == 3) || (dim1 == 3 && dim2 == 1)
        core = permutedims(_c3squeeze2(txm(ChebFun3, txm(ChebFun3, f.core, _c3sumrow(f.cols), 1),
                                           _c3sumrow(f.tubes), 3)))
        return simplify(mtimes(f.rows, core))
    elseif (dim1 == 2 && dim2 == 3) || (dim1 == 3 && dim2 == 2)
        core = _c3squeeze2(txm(ChebFun3, txm(ChebFun3, f.core, _c3sumrow(f.rows), 2),
                               _c3sumrow(f.tubes), 3))
        return simplify(mtimes(f.cols, core))
    end
    cheb_error("CHEBFUN:CHEBFUN3:sum2:dims",
               "dims must be a row vector containing two of 1, 2, and 3.")
end

"""
    I = sum3(f::ChebFun3)

Port of @chebfun3/sum3.m: the definite integral of `f` over its domain.
"""
function sum3(f::ChebFun3)
    isempty(f) && return Float64[]
    I = txm(ChebFun3,
            txm(ChebFun3,
                txm(ChebFun3, f.core, _c3sumrow(f.cols), 1),   # integrals wrt x
                _c3sumrow(f.rows), 2),                          # integrals wrt y
            _c3sumrow(f.tubes), 3)                              # integrals wrt z
    return I[1]
end

"""
    I = integral(f::ChebFun3)            (= sum3(f))
    I = integral(f::ChebFun3, C)         (line integral along the curve C)

Port of @chebfun3/integral.m.  `C` is a ChebFun with three columns
(a parametrised curve in 3D).
"""
function integral(f::ChebFun3, varargin...)
    isempty(f) && return Float64[]
    if length(varargin) == 0              # Another way to do sum3(f)
        return sum3(f)
    end
    curve = varargin[1]
    if curve isa ChebFun && numColumns(curve) == 3
        xCurve = curve[:, 1]
        yCurve = curve[:, 2]
        zCurve = curve[:, 3]
        diffC = diff(curve)
        ds_squared = power(diffC[:, 1], 2) + power(diffC[:, 2], 2) + power(diffC[:, 3], 2)
        return sum(times(feval(f, xCurve, yCurve, zCurve), sqrt(ds_squared)), curve.domain)
    end
    cheb_error("CHEBFUN:CHEBFUN3:integral:badInputs", "Unrecognised input arguments.")
end

"""
    I = integral2(f::ChebFun3)        (= sum2(f))
    I = integral2(f::ChebFun3, dims)  (= sum2(f, dims))
    I = integral2(f::ChebFun3, S)     (surface integral over the chebfun2v S)

Port of @chebfun3/integral2.m.
"""
function integral2(f::ChebFun3, S = nothing)
    isempty(f) && return Float64[]
    if S === nothing
        return sum2(f)
    elseif _c3isa(S, :ChebFun2v)
        S_compon = S.components
        S1 = S_compon[1]; S2 = S_compon[2]; S3 = S_compon[3]
        diffCu = diff(S, 1, 2)  # Note the Chebfun2 convention to
        diffCv = diff(S, 1, 1)  # use 2 for the 1st variable.
        ds = _c3integral2_cross(diffCu, diffCv)
        ff = f
        op = (u, v) -> feval(ff, feval(S1, u, v), feval(S2, u, v), feval(S3, u, v))
        return sum2(times(chebfun2(op, S1.domain), ds))
    elseif (S isa AbstractArray) && length(S) == 2
        return sum2(f, S)
    end
    cheb_error("CHEBFUN:CHEBFUN3:integral2:nargin", "Incorrect number of input arguments.")
end
function _c3integral2_cross(F, G)
    Fc = F.components; Gc = G.components
    H1 = minus(times(Fc[2], Gc[3]), times(Fc[3], Gc[2]))
    H2 = minus(times(Fc[3], Gc[1]), times(Fc[1], Gc[3]))
    H3 = minus(times(Fc[1], Gc[2]), times(Fc[2], Gc[1]))
    return chebfun2((u, v) -> sqrt(abs(feval(H1, u, v)^2 + feval(H2, u, v)^2 +
                                       feval(H3, u, v)^2)), H1.domain)
end

"""
    I = integral3(f::ChebFun3)          (= sum3(f))
    I = integral3(f::ChebFun3, dom)     (integral over the sub-cuboid dom)

Port of @chebfun3/integral3.m.
"""
function integral3(f::ChebFun3, dom = nothing)
    isempty(f) && return Float64[]
    if dom === nothing
        return sum3(f)
    elseif dom isa AbstractArray{<:Number} && length(dom) == 6
        g = restrict(f, dom)
        return sum3(g)
    end
    cheb_error("CHEBFUN:CHEBFUN3:integral3:baddomain", "Domain should have six corners.")
end

# --------------------------------------------------------------- cumsum -----
"""
    cumsum(f::ChebFun3)         (indefinite integral in x)
    cumsum(f::ChebFun3, dim)

Port of @chebfun3/cumsum.m.
"""
function Base.cumsum(f::ChebFun3, dim::Integer = 1)
    isempty(f) && return Float64[]
    f = copy(f)
    if dim == 1
        f.cols = cumsum(f.cols)
    elseif dim == 2
        f.rows = cumsum(f.rows)
    elseif dim == 3
        f.tubes = cumsum(f.tubes)
    else
        cheb_error("CHEBFUN:CHEBFUN3:cumsum:dim", "Integration direction must be x, y, or z.")
    end
    return f
end

"""
    cumsum2(f::ChebFun3, dims = [1, 2])

Port of @chebfun3/cumsum2.m: indefinite integral in two variables.
"""
function cumsum2(f::ChebFun3, dims = [1, 2])
    isempty(f) && return Float64[]
    if length(dims) != 2
        cheb_error("CHEBFUN:CHEBFUN3:cumsum2:dims", "Dims should have 2 entries.")
    end
    f = copy(f)
    if 1 in dims
        f.cols = cumsum(f.cols)
    end
    if 2 in dims
        f.rows = cumsum(f.rows)
    end
    if 3 in dims
        f.tubes = cumsum(f.tubes)
    end
    return f
end

"""
    cumsum3(f::ChebFun3)

Port of @chebfun3/cumsum3.m: indefinite integral in all variables.
"""
function cumsum3(f::ChebFun3)
    isempty(f) && return Float64[]
    f = copy(f)
    f.cols = cumsum(f.cols)     # CUMSUM along the cols.
    f.rows = cumsum(f.rows)     # CUMSUM along the rows.
    f.tubes = cumsum(f.tubes)   # CUMSUM along the tubes.
    return f
end

# ----------------------------------------------------------------- diff -----
"""
    diff(F::ChebFun3)                 (d/dx)
    diff(F::ChebFun3, k)              (k-th derivative in x)
    diff(F::ChebFun3, k, dim)         (k-th derivative in variable dim)
    diff(F::ChebFun3, [kx, ky, kz])   (mixed derivative)
    diff(F::ChebFun3, [k1, k2], [d1, d2])

Port of @chebfun3/diff.m.
"""
function Base.diff(F::ChebFun3, k = 1, dim = nothing)
    isempty(F) && return F
    nargin = dim === nothing ? 2 : 3
    if nargin == 2
        if length(k) == 1
            dim = 1
        end
    elseif nargin == 3 && length(dim) != 1 && length(dim) != 2
        cheb_error("CHEBFUN:CHEBFUN3:diff:dim", "Dim should have either 1 or 2 entries.")
    end
    F = copy(F)
    if length(k) == 3 && nargin < 3
        F.cols = diff(F.cols, Int(k[1]))
        F.rows = diff(F.rows, Int(k[2]))
        F.tubes = diff(F.tubes, Int(k[3]))
    elseif length(k) == 2 && nargin == 3 && length(k) == length(dim)
        d = collect(dim); kk = collect(k)
        loc1 = findfirst(==(1), d)
        loc2 = findfirst(==(2), d)
        loc3 = findfirst(==(3), d)
        if loc1 !== nothing
            F.cols = diff(F.cols, Int(kk[loc1]))
        end
        if loc2 !== nothing
            F.rows = diff(F.rows, Int(kk[loc2]))
        end
        if loc3 !== nothing
            F.tubes = diff(F.tubes, Int(kk[loc3]))
        end
    elseif first(dim) == 1
        F.cols = diff(F.cols, Int(first(k)))
    elseif first(dim) == 2
        F.rows = diff(F.rows, Int(first(k)))
    elseif first(dim) == 3
        F.tubes = diff(F.tubes, Int(first(k)))
    else
        cheb_error("CHEBFUN:CHEBFUN3s:diff:dim", "Can compute derivative in x, y or z only.")
    end
    return F
end

"""Port of @chebfun3/diffx.m: `diff(f, n, 1)`."""
diffx(f::ChebFun3, n = 1) = diff(f, n, 1)
"""Port of @chebfun3/diffy.m: `diff(f, n, 2)`."""
diffy(f::ChebFun3, n = 1) = diff(f, n, 2)
"""Port of @chebfun3/diffz.m: `diff(f, n, 3)`."""
diffz(f::ChebFun3, n = 1) = diff(f, n, 3)

# ----------------------------------------------------------------- mean -----
"""
    mean(f::ChebFun3, dim = 1)

Port of @chebfun3/mean.m: average of `f` in one variable (a chebfun2).
"""
function mean(f::ChebFun3, dim::Integer = 1)
    isempty(f) && return ChebFun3()
    dom = f.domain
    s = sum(f, dim)
    if dim == 1
        return s / (dom[2] - dom[1])   # Mean in the x direction (default)
    elseif dim == 2
        return s / (dom[4] - dom[3])   # Mean in the y direction
    elseif dim == 3
        return s / (dom[6] - dom[5])   # Mean in the z direction
    end
    cheb_error("CHEBFUN:CHEBFUN3:mean:dim", "dim must be 1, 2, or 3.")
end

"""
    mean2(f::ChebFun3, dims = [1, 2])

Port of @chebfun3/mean2.m: average of `f` in two variables (a ChebFun).
"""
function mean2(f::ChebFun3, dims = [1, 2])
    isempty(f) && return Float64[]
    dim1 = dims[1]; dim2 = dims[2]
    dom = f.domain
    if (dim1 == 1 && dim2 == 2) || (dim1 == 2 && dim2 == 1)
        dom2 = dom[1:4]
    elseif (dim1 == 1 && dim2 == 3) || (dim1 == 3 && dim2 == 1)
        dom2 = [dom[1:2]; dom[5:6]]
    elseif (dim1 == 2 && dim2 == 3) || (dim1 == 3 && dim2 == 2)
        dom2 = dom[3:6]
    else
        cheb_error("CHEBFUN:CHEBFUN3:mean2:dims", "dims must be [1,2], [1,3], or [2,3].")
    end
    return mrdivide_c3num(sum2(f, dims), (dom2[2] - dom2[1]) * (dom2[4] - dom2[3]))
end
mrdivide_c3num(g::ChebFun, c::Number) = times(g, 1 / c)
mrdivide_c3num(g, c::Number) = g / c

"""
    mean3(f::ChebFun3)

Port of @chebfun3/mean3.m: the mean value of `f` over its domain.
"""
function mean3(f::ChebFun3)
    isempty(f) && return Float64[]
    return sum3(f) / domainvolume(f)
end

# ------------------------------------------------------------------ std -----
"""
    std(f::ChebFun3)                 (along x)
    std(f::ChebFun3, nothing, dim)

Port of @chebfun3/std.m: standard deviation of `f` along one variable (a
chebfun2).
"""
function std(f::ChebFun3, flag = nothing, dim = 1)
    isempty(f) && return chebfun2()
    dom = f.domain
    if dim == 1          # x-variable.
        m1 = mean(f, 1)
        mx = chebfun3(VecOp((x, y, z) -> _c3feval2(m1, y, z)), dom)
        return sqrt(times(1 / (dom[2] - dom[1]), sum(power(minus(f, mx), 2), 1)))
    elseif dim == 2      # y-variable.
        m2 = mean(f, 2)
        my = chebfun3(VecOp((x, y, z) -> _c3feval2(m2, x, z)), dom)
        return sqrt(times(1 / (dom[4] - dom[3]), sum(power(minus(f, my), 2), 2)))
    elseif dim == 3      # z-variable.
        m3 = mean(f, 3)
        mz = chebfun3(VecOp((x, y, z) -> _c3feval2(m3, x, y)), dom)
        return sqrt(times(1 / (dom[6] - dom[5]), sum(power(minus(f, mz), 2), 3)))
    end
    cheb_error("CHEBFUN:CHEBFUN3:std:dim", "Third argument should have value 1, 2 or 3.")
end
# Evaluate a chebfun2 at arrays of points, keeping the shape.
function _c3feval2(g, x, y)
    (x isa Number && y isa Number) && return feval(g, x, y)
    v = feval(g, vec(collect(x)), vec(collect(y)))
    return reshape(v, size(x))
end

"""
    std2(f::ChebFun3)                   (along x and y)
    std2(f::ChebFun3, nothing, dims)

Port of @chebfun3/std2.m: standard deviation of `f` along two variables (a
ChebFun).
"""
function std2(f::ChebFun3, flag = nothing, dims = [1, 2])
    isempty(f) && return ChebFun()
    dom = f.domain
    dim1 = dims[1]; dim2 = dims[2]
    if (dim1 == 1 && dim2 == 2) || (dim1 == 2 && dim2 == 1)
        m12 = mean2(f, [1, 2])
        mxy = chebfun3(VecOp((x, y, z) -> _c3feval_shape(m12, z)), dom)
        return sqrt(times(1 / ((dom[2] - dom[1]) * (dom[4] - dom[3])),
                          sum2(power(minus(f, mxy), 2), [1, 2])))
    elseif (dim1 == 1 && dim2 == 3) || (dim1 == 3 && dim2 == 1)
        m13 = mean2(f, [1, 3])
        mxz = chebfun3(VecOp((x, y, z) -> _c3feval_shape(m13, y)), dom)
        return sqrt(times(1 / ((dom[2] - dom[1]) * (dom[6] - dom[5])),
                          sum2(power(minus(f, mxz), 2), [1, 3])))
    elseif (dim1 == 2 && dim2 == 3) || (dim1 == 3 && dim2 == 2)
        m23 = mean2(f, [2, 3])
        myz = chebfun3(VecOp((x, y, z) -> _c3feval_shape(m23, x)), dom)
        return sqrt(times(1 / ((dom[4] - dom[3]) * (dom[6] - dom[5])),
                          sum2(power(minus(f, myz), 2), [2, 3])))
    end
    cheb_error("CHEBFUN:CHEBFUN3:std2:dims",
               "Third argument should contain two distinct values from 1, 2 or 3.")
end

"""
    std3(f::ChebFun3)

Port of @chebfun3/std3.m: standard deviation of `f` over its domain.
"""
function std3(f::ChebFun3)
    h = minus(f, mean3(f))
    return msqrt(mean3(times(h, conj(h))))
end

# ------------------------------------------------------------- gradient -----
"""
    G = gradient(f::ChebFun3)                       (a ChebFun3v)
    fx, fy, fz = gradient(f::ChebFun3; nargout = 3)

Port of @chebfun3/gradient.m.
"""
function gradient(f::ChebFun3; nargout::Int = 1)
    F = chebfun3v(diffx(f), diffy(f), diffz(f))
    nargout <= 1 && return F
    return Tuple(F.components)
end

"""Port of @chebfun3/grad.m (same as `gradient`)."""
grad(f::ChebFun3; nargout::Int = 1) = gradient(f; nargout = nargout)

"""
    N = normal(F::ChebFun3)
    N = normal(F::ChebFun3, "unit")

Port of @chebfun3/normal.m: the normal vector `grad(F)` of the level
surfaces of `F` (normalised with "unit").
"""
function normal(F::ChebFun3, varargin...)
    N = grad(F)
    if length(varargin) > 0
        if _c3streq(varargin[1], "unit")
            nrm = norm(N)
            if nrm == 0
                cheb_error("CHEBFUN:CHEBFUN3:normal:zeroNormal", "Normal vector is zero")
            else
                N = rdivide(N, nrm)
            end
        end
    end
    return N
end

"""
    J = jacobian(f::ChebFun3, g::ChebFun3, h::ChebFun3)

Port of @chebfun3/jacobian.m: the determinant of the Jacobian of (f, g, h).
"""
function jacobian(f::ChebFun3, g::ChebFun3, h::ChebFun3)
    (isempty(f) || isempty(g) || isempty(h)) && return Float64[]
    return jacobian(chebfun3v([f, g, h]))
end

"""
    L = laplacian(f::ChebFun3)

Port of @chebfun3/laplacian.m: `f_xx + f_yy + f_zz`.
"""
function laplacian(f::ChebFun3)
    diff1 = diff(f, 2, 1)
    diff2 = diff(f, 2, 2)
    diff3 = diff(f, 2, 3)
    vscales = vscale(diff1) + vscale(diff2) + vscale(diff3)
    if vscales == 0
        return chebfun3(0)
    end
    m = 51 # size of sampling grid
    LVals = sample(diff1, m, m, m) .+ sample(diff2, m, m, m) .+ sample(diff3, m, m, m)
    LVscale = mmaximum(vec(abs.(LVals)))
    kappa = vscales / LVscale
    pref = chebfunpref()
    eps_ = pref.cheb3Prefs.chebfun3eps
    tol = eps_ * kappa
    d1 = diff1; d2 = diff2; d3 = diff3
    return chebfun3(VecOp((x, y, z) -> feval(d1, x, y, z) .+ feval(d2, x, y, z) .+
                                       feval(d3, x, y, z)), f.domain, "eps", tol)
end
"""Port of @chebfun3/lap.m (same as `laplacian`)."""
lap(f::ChebFun3) = laplacian(f)

"""
    B = biharmonic(f::ChebFun3)

Port of @chebfun3/biharmonic.m: the biharmonic operator applied to `f`.
"""
function biharmonic(f::ChebFun3)
    diff4x = diff(f, 4, 1)
    diff4y = diff(f, 4, 2)
    diff4z = diff(f, 4, 3)
    diff2x2y = mtimes(2, diff(diff(f, 2, 1), 2, 2))
    diff2x2z = mtimes(2, diff(diff(f, 2, 1), 2, 3))
    diff2y2z = mtimes(2, diff(diff(f, 2, 2), 2, 3))
    vscales = [vscale(diff4x), vscale(diff4y), vscale(diff4z),
               vscale(diff2x2y), vscale(diff2x2z), vscale(diff2y2z)]
    m = 51 # size of sampling grid
    BVals = sample(diff4x, m, m, m) .+ sample(diff4y, m, m, m) .+
            sample(diff4z, m, m, m) .+ sample(diff2x2y, m, m, m) .+
            sample(diff2x2z, m, m, m) .+ sample(diff2y2z, m, m, m)
    BVscale = mmaximum(vec(abs.(BVals)))
    kappa = sum(vscales) / BVscale
    eps_ = chebfunpref().cheb3Prefs.chebfun3eps
    tol = eps_ * kappa
    ds = (diff4x, diff4y, diff4z, diff2x2y, diff2x2z, diff2y2z)
    return chebfun3(VecOp((x, y, z) -> feval(ds[1], x, y, z) .+ feval(ds[2], x, y, z) .+
                                       feval(ds[3], x, y, z) .+ feval(ds[4], x, y, z) .+
                                       feval(ds[5], x, y, z) .+ feval(ds[6], x, y, z)),
                    f.domain, "eps", tol)
end
"""Port of @chebfun3/biharm.m (same as `biharmonic`)."""
biharm(f::ChebFun3) = biharmonic(f)
