# Data parts of the plotting methods of @chebfun3: plot.m, slice.m,
# isosurface.m, scan.m, surf.m, coreplot.m, plotcoeffs.m.  No graphics: each
# function returns (as an MStruct) the data MATLAB passes to its graphics
# primitives (slice, patch(isosurface(...)), surf, scatter3).

# MATLAB meshgrid of linspace(dom(1), dom(2), n) etc.
function _c3plotgrid(dom, numpts)
    return _c3meshgrid(linspace(dom[1], dom[2], numpts), linspace(dom[3], dom[4], numpts),
                       linspace(dom[5], dom[6], numpts))
end

"""
    d = plotData(f::ChebFun3)
    d = plotData(x::ChebFun3, y::ChebFun3, z::ChebFun3[, f::ChebFun3])

Data of @chebfun3/plot.m.  For one chebfun3: the 151^3 `meshgrid` values
`d.xx, d.yy, d.zz, d.v` (`angle(-v)` for complex `f`, `d.isReal`) and the
slice positions `d.xSlices, d.ySlices, d.zSlices` (the faces of the
domain).  For a parametrised volume (x, y, z, f): the six boundary faces as
chebfun2 objects `d.faces` (each a tuple `(x, y, z, f)` of slices).
"""
function plotData(f::ChebFun3, varargin...)
    if length(varargin) <= 1
        dom = f.domain
        numpts = 151
        xx, yy, zz = _c3plotgrid(dom, numpts)
        v = feval(f, xx, yy, zz)
        isR = isreal(v)
        return MStruct(xx = xx, yy = yy, zz = zz, v = isR ? v : angle.(-v), isReal = isR,
                       xSlices = [dom[1], dom[2]], ySlices = [dom[3], dom[4]],
                       zSlices = [dom[5], dom[6]])
    end
    if length(varargin) == 2
        x = f; y = varargin[1]; z = varargin[2]; F = z
    else
        x = f; y = varargin[1]; z = varargin[2]; F = varargin[3]
    end
    if !domainCheck(x, y) || !domainCheck(x, z) || !domainCheck(x, F)
        cheb_error("CHEBFUN:CHEBFUN3:PLOT:domain", "The Chebfun3 objects must have the same domain.")
    end
    d = x.domain
    subs = ((d[1], :, :), (d[2], :, :), (:, d[3], :), (:, d[4], :), (:, :, d[5]), (:, :, d[6]))
    faces = [(feval(x, s...), feval(y, s...), feval(z, s...), feval(F, s...)) for s in subs]
    return MStruct(faces = faces)
end

"""
    d = sliceData(f::ChebFun3)
    d = sliceData(f::ChebFun3, "noslider")
    d = sliceData(f::ChebFun3, xslice, yslice, zslice)

Data of @chebfun3/slice.m: the 51^3 `meshgrid` values (`angle(-v)` for
complex `f`) and the slice positions (by default the location of the
maximum of `f` (of `|f|` if complex), as in MATLAB's 'noslider' / GUI
initialisation).
"""
function sliceData(f::ChebFun3, varargin...)
    dom = f.domain
    numpts = 51
    xx, yy, zz = _c3plotgrid(dom, numpts)
    v = feval(f, xx, yy, zz)
    isR = isreal(v)
    if length(varargin) == 0 || (length(varargin) == 1 && _c3streq(varargin[1], "noslider"))
        w = isR ? real.(vec(v)) : abs.(vec(v))
        ind = findlast(w .== maximum(w))
        xslice = xx[ind]; yslice = yy[ind]; zslice = zz[ind]
    elseif length(varargin) == 3
        xslice, yslice, zslice = varargin
    else
        cheb_error("CHEBFUN:CHEBFUN3:slice:inputs", "Unrecognized inputs.")
    end
    return MStruct(xx = xx, yy = yy, zz = zz, v = isR ? v : angle.(-v), isReal = isR,
                   xslice = xslice, yslice = yslice, zslice = zslice)
end

"""
    d = isosurfaceData(f::ChebFun3)
    d = isosurfaceData(f::ChebFun3, "noslider")
    d = isosurfaceData(f::ChebFun3, isoval[, color])
    ... (also "npts", n)

Data of @chebfun3/isosurface.m: the `meshgrid` values `v` (`abs(v)` for
complex `f`; default 51^3 points) and the level(s) `d.isovals` that MATLAB
draws (three levels with "noslider", the mean value for the GUI).
"""
function isosurfaceData(f::ChebFun3, varargin...)
    numpts = nothing
    for k in eachindex(varargin)
        if _c3streq(varargin[k], "npts")
            numpts = varargin[k+1]
        end
    end
    numpts === nothing && (numpts = 51)
    dom = f.domain
    xx, yy, zz = _c3plotgrid(dom, numpts)
    v = feval(f, xx, yy, zz)
    if !isreal(v)
        v = abs.(v)
    end
    v = real.(v)
    fMin = minimum(v)
    fMax = maximum(v)
    if length(varargin) == 1 && _c3streq(varargin[1], "noslider")
        fMean = (fMin + fMax) / 2
        isovals = [(fMin + fMean) / 2, fMean, (fMean + fMax) / 2]
    elseif length(varargin) == 0 || (length(varargin) == 2 && _c3streq(varargin[1], "npts"))
        isovals = [(fMin + fMax) / 2]
    else
        isovals = collect(Float64, vec([varargin[1];]))
    end
    return MStruct(xx = xx, yy = yy, zz = zz, v = v, isovals = isovals)
end

"""
    d = scanData(f::ChebFun3[, dim][, "hold"])

Data of @chebfun3/scan.m: the 51^3 `meshgrid` values (`angle(-v)` for
complex `f`) and the positions of the slices shown one after the other in
direction `dim` (9 slices, or 3 with "hold").
"""
function scanData(f::ChebFun3, varargin...)
    noSlices = 9
    noHoldSlices = 3
    dom = f.domain
    isHold = false
    dim = 1
    if length(varargin) == 1
        if _c3streq(varargin[1], "hold")
            isHold = true
        elseif _c3streq(varargin[1], "ct")
            dim = 1
        else
            dim = varargin[1]
        end
    elseif length(varargin) == 2
        if _c3streq(varargin[1], "hold")
            isHold = true
            dim = varargin[2]
        elseif _c3streq(varargin[2], "hold")
            isHold = true
            dim = varargin[1]
        end
    end
    numpts = 51
    xx, yy, zz = _c3plotgrid(dom, numpts)
    vv = feval(f, xx, yy, zz)
    isR = isreal(vv)
    nS = isHold ? noHoldSlices : noSlices
    slices = linspace(dom[2dim-1], dom[2dim], nS)
    return MStruct(xx = xx, yy = yy, zz = zz, v = isR ? vv : angle.(-vv), isReal = isR,
                   dim = dim, slices = slices, isHold = isHold)
end

"""
    d = surfData(f::ChebFun3)

Data of @chebfun3/surf.m: the value range `d.Bnd` of `f` on a 51^3 grid and
the values on the three initial slices x = a, y = c, z = e (as `ndgrid`
arrays).  Complex-valued functions are an error (use slice).
"""
function surfData(f::ChebFun3, varargin...)
    dom = f.domain
    numpts = 51
    xx2, yy2, zz2 = _c3ndgrid(linspace(dom[1], dom[2], numpts), linspace(dom[3], dom[4], numpts),
                              linspace(dom[5], dom[6], numpts))
    F = feval(f, xx2, yy2, zz2)
    if !isreal(F)
        cheb_error("CHEBFUN:CHEBFUN3:surf:complex",
                   "Complex-valued function: Use slice instead of surf.")
    end
    F = real.(F)
    a = minimum(F) - eps()
    b = maximum(F) + eps()
    lin(i) = linspace(dom[2i-1], dom[2i], numpts)
    yy1, zz1 = _c3ndgrid(lin(2), lin(3))
    vx = feval(f, dom[1] * ones(numpts, numpts), yy1, zz1)
    xx3, zz3 = _c3ndgrid(lin(1), lin(3))
    vy = feval(f, xx3, dom[3] * ones(numpts, numpts), zz3)
    xx4, yy4 = _c3ndgrid(lin(1), lin(2))
    vz = feval(f, xx4, yy4, dom[5] * ones(numpts, numpts))
    return MStruct(Bnd = [a, b], yz = (yy1, zz1, vx), xz = (xx3, zz3, vy), xy = (xx4, yy4, vz))
end

"""
    d = coreplotData(f::ChebFun3)

Data of @chebfun3/coreplot.m: the indices of the core tensor entries and
`log10(abs(core))` (scatter3 data).
"""
function coreplotData(f::ChebFun3, varargin...)
    isempty(f) && return nothing
    T = f.core
    l1, l2, l3 = size(T)
    ind1 = vec([i for i in 1:l1, j in 1:l2, k in 1:l3])
    ind2 = vec([j for i in 1:l1, j in 1:l2, k in 1:l3])
    ind3 = vec([k for i in 1:l1, j in 1:l2, k in 1:l3])
    return MStruct(ind1 = ind1, ind2 = ind2, ind3 = ind3, c = log10.(abs.(vec(T))))
end

"""
    d = plotcoeffsData(f::ChebFun3)

Data of @chebfun3/plotcoeffs.m: the absolute values of the coefficients of
the columns, rows and tubes (MATLAB plots them with plotcoeffs of the three
quasimatrices in three subplots).
"""
function plotcoeffsData(f::ChebFun3, varargin...)
    isempty(f) && return nothing
    _, fCols, fRows, fTubes = tucker(f; nargout = 4)
    trig = _c3tech(f.cols) === TrigTech
    c(F) = abs.(_c3mat(trig ? trigcoeffs(F) : chebcoeffs(F)))
    return MStruct(cols = c(fCols), rows = c(fRows), tubes = c(fTubes))
end
