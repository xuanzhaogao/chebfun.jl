# ---------------------------------------------------------- plotting data ----
# The graphical methods quiver, quiver3 and surf: these functions return the
# data that MATLAB would plot (an MStruct) instead of drawing (cf. surfData
# etc. for SEPARABLEAPPROX objects in plotdata.jl).

# Split off the 'numpts' option.
function _c2v_numpts(numpts, varargin)
    args = Any[varargin...]
    argin = Any[]
    while !isempty(args)
        if _sa_streq(args[1], "numpts")
            numpts = args[2]
            deleteat!(args, 1:2)
        else
            push!(argin, popfirst!(args))
        end
    end
    return numpts, argin
end

"""
    data = quiverData(F::ChebFun2v, ...)
    data = quiverData(F, "numpts", n)
    data = quiverData(xx, yy, F, ...)

Data of QUIVER(F) for a CHEBFUN2V with two components (port of the data part
of @chebfun2v/quiver.m): an MStruct with fields `x`, `y` (the arrow
locations; by default an n x n uniform grid of the domain, n = 10), `u`, `v`
(the components there), `axis` (1.1*domain) and `options` (remaining
plotting options).  A CHEBFUN2V with three components gives the
`quiver3Data`.
"""
function quiverData(F::ChebFun2v, varargin...)
    numpts, argin = _c2v_numpts(10, varargin)
    # Empty check:
    isempty(F) && return MStruct()
    nF = F.nComponents
    if nF == 3
        # Call quiver3 instead.
        return quiver3Data(F, argin...)
    end
    dom = F.components[1].domain
    x = linspace(dom[1], dom[2], numpts)
    y = linspace(dom[3], dom[4], numpts)
    xx, yy = _sa_meshgrid(x, y)
    return quiverData(xx, yy, F, argin...)
end

function quiverData(xx::AbstractArray, yy::AbstractArray, F::ChebFun2v, varargin...)
    numpts, argin = _c2v_numpts(10, varargin)
    nF = F.nComponents
    if nF == 3
        # Call quiver3 instead.
        return quiver3Data(F, argin...)
    end
    F1 = F.components[1]
    F2 = F.components[2]
    vals1 = feval(F1, xx, yy)
    vals2 = feval(F2, xx, yy)
    dom = F1.domain
    return MStruct(x = xx, y = yy, u = vals1, v = vals2, axis = 1.1 .* dom, options = argin)
end

"""
    data = quiver3Data(F::ChebFun2v, ...)
    data = quiver3Data(F, "numpts", n)
    data = quiver3Data(zz, F, ...)
    data = quiver3Data(xx, yy, zz, F, ...)

Data of QUIVER3(F) for a CHEBFUN2V with three components (port of the data
part of @chebfun2v/quiver3.m): an MStruct with fields `x`, `y`, `z` (the
arrow locations; by default an n x n uniform grid of the domain with z = 0,
n = 20), `u`, `v`, `w` (the components) and `options`.  A CHEBFUN2V with two
components gives the `quiverData`.
"""
function quiver3Data(F::ChebFun2v, varargin...)
    numpts, argin = _c2v_numpts(20, varargin)
    # Empty check:
    isempty(F) && return MStruct()
    nF = F.nComponents
    if nF == 2
        return quiverData(F, argin...)
    end
    dom = F.components[1].domain
    x = linspace(dom[1], dom[2], numpts)
    y = linspace(dom[3], dom[4], numpts)
    xx, yy = _sa_meshgrid(x, y)
    zz = zeros(size(xx))
    vals1 = feval(F.components[1], xx, yy)
    vals2 = feval(F.components[2], xx, yy)
    vals3 = feval(F.components[3], xx, yy)
    return MStruct(x = xx, y = yy, z = zz, u = vals1, v = vals2, w = vals3, options = argin)
end

# quiver3(zz, F): arrows at the heights zz over the default grid.  (In
# MATLAB this branch fails with `F.nComponents` of a double; the evident
# intent is ported.)
function quiver3Data(zz::AbstractArray, F::ChebFun2v, varargin...)
    numpts, argin = _c2v_numpts(20, varargin)
    nF = F.nComponents
    if nF == 2
        return quiverData(F, argin...)
    end
    dom = F.components[1].domain
    x = linspace(dom[1], dom[2], numpts)
    y = linspace(dom[3], dom[4], numpts)
    xx, yy = _sa_meshgrid(x, y)
    vals1 = feval(F.components[1], xx, yy)
    vals2 = feval(F.components[2], xx, yy)
    vals3 = feval(F.components[3], xx, yy)
    return MStruct(x = xx, y = yy, z = zz, u = vals1, v = vals2, w = vals3, options = argin)
end

function quiver3Data(xx::AbstractArray, yy::AbstractArray, zz::AbstractArray, F::ChebFun2v,
                     varargin...)
    numpts, argin = _c2v_numpts(20, varargin)
    dom = F.components[1].domain
    xdata = linspace(dom[1], dom[2], size(xx, 1))
    ydata = linspace(dom[3], dom[4], size(yy, 2))
    mxdata, mydata = _sa_meshgrid(xdata, ydata)
    vals1 = feval(F.components[1], mxdata, mydata)
    vals2 = feval(F.components[2], mxdata, mydata)
    vals3 = feval(F.components[3], mxdata, mydata)
    return MStruct(x = xx, y = yy, z = zz, u = vals1, v = vals2, w = vals3, options = argin)
end

"""
    data = surfData(F::ChebFun2v, ...)
    data = surfData(F, "-k")

Data of SURF(F) for a CHEBFUN2V with three components, the parametric
surface (F1, F2, F3) (port of the data part of @chebfun2v/surf.m): the
`surfData(F1, F2, F3, ...)` MStruct (fields `x`, `y`, `z`, `C`, `options`,
on a 200 x 200 uniform grid).  With a line style (e.g. "-k") the images of
the four sides of the domain (100 Chebyshev points each) are added in the
field `lines` (a vector of n x 3 matrices [x y z]), with `linestyle` and
`color`.
"""
function surfData(F::ChebFun2v, varargin...)
    numpts = 100
    isempty(F) && return surfData(chebfun2())
    nF = F.nComponents
    if nF == 2
        cheb_error("CHEBFUN:CHEBFUN2V:surf:notEnoughComponents",
                   "CHEBFUN2V does not represent a surface as it has only two components")
    end
    F1 = F.components[1]
    F2 = F.components[2]
    F3 = F.components[3]
    if !isempty(varargin) && varargin[1] isa AbstractString && length(varargin[1]) < 5
        ll = String[m.match for m in eachmatch(r"[-:.]+", varargin[1])]
        cc = String[m.match for m in eachmatch(r"[bgrcmykw]", varargin[1])]  # color
        if !isempty(ll)
            if lowercase(ll[1]) == "."
                ll = String[]
            elseif lowercase(ll[1]) == ".-"
                ll[1] = "-"
            end
        end
        plotline = !isempty(ll)   # plot row and col pivot lines?
        if isempty(cc)
            cc = ["k"]
        end
        data = surfData(F1, F2, F3, varargin[2:end]...)
        if plotline
            dom = F1.domain
            x = chebpts(numpts, dom[1:2])
            lft = dom[3] * ones(length(x))
            rght = dom[4] * ones(length(x))
            y = chebpts(numpts, dom[3:4])
            dwn = dom[1] * ones(length(x))
            up = dom[2] * ones(length(x))
            lines = Matrix{Float64}[]
            for (a, b) in ((x, lft), (x, rght), (dwn, y), (up, y))
                push!(lines, hcat(vec(F1(a, b)), vec(F2(a, b)), vec(F3(a, b))))
            end
            data.lines = lines
            data.linestyle = ll[1]
            data.color = cc[1]
        end
        return data
    else
        return surfData(F1, F2, F3, varargin...)
    end
end
