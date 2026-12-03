# Ports of @chebfun/surf.m, surface.m, surfc.m, mesh.m, waterfall.m,
# cylinder.m.

for fn in (:surf, :surface, :surfc, :mesh, :waterfall)
    @eval begin
        $fn(u, varargin...) = $fn(ChebAxes(), u, varargin...)
        $fn(ax::ChebAxes, u, varargin...) = throw(MethodError($fn, (ax, u, varargin...)))
    end
end

# Shared preamble of surf.m, surfc.m and mesh.m: returns (u, t, varargin,
# transState, n).
function _chebfun_surf_prepare(u, varargin, name::AbstractString, numptsId::AbstractString)
    varargin = collect(Any, varargin)
    nargin = 1 + length(varargin)
    transState = _plotcolumn(u, 1).isTransposed
    if transState
        u = transpose(u)
    end
    n = numColumns(u)
    t = collect(1.0:n)
    if nargin > 1 && _isnumarg(varargin[1]) && length(varargin[1]) == numColumns(u)
        t = Float64.(vec(collect(varargin[1])))
        deleteat!(varargin, 1)
    end
    if length(varargin) > 1 && _mstrcmpi(varargin[1], "numpts")
        deleteat!(varargin, 1:2)
        cheb_warn(numptsId, "NUMPTS option is deprecated.")
    end
    if length(t) != n
        cheb_error("CHEBFUN:CHEBFUN:$name:szet",
                   "Length of T should equal the number of quasimatrices in U")
    end
    if !isreal(u) || !all(isreal, t)
        cheb_warn("CHEBFUN:CHEBFUN:$name:imaginary",
                  "Imaginary parts of complex T and/or U arguments ignored")
        u = real(u)
        t = real.(t)
    end
    return u, t, varargin, transState, n
end

# Convert to an array-valued CHEBFUN (error for a genuine quasimatrix).
function _chebfun_surf_quasi2cheb(u, errId, msg)
    u = quasi2cheb(u)
    if numel(u) > 1
        cheb_error(errId, msg)
    end
    return _asChebFun(u)
end

"""
    ax = surf([ax,] U)   /   surf([ax,] U, t, args...)

Port of @chebfun/surf.m: surface plot of the array-valued CHEBFUN or
quasimatrix `U` (columns at the "times" `t`, default `1:n`), using the
plotData line data, with `'edgealpha', 0` and `shading interp`.  A single
column is plotted with [`waterfall`](@ref).  `ax.output = (h,)`.
"""
function surf(ax::ChebAxes, u::AbstractChebfun, varargin...)
    u, t, varargin, transState, n =
        _chebfun_surf_prepare(u, varargin, "surf", "CHEBFUN:CHEBFUN:surf:numpts")

    if n == 1
        return waterfall(ax, u, t, varargin...)
    end

    # Convert to a quasimatrix:
    u = _chebfun_surf_quasi2cheb(u, "CHEBFUN:CHEBFUN:surf:quasi",
                                 "SURF does not support quasimatrices.")

    # Get the data:
    data = plotData(u)
    uu = _pmat(data.yLine)
    xx = repeat(_pmat(data.xLine), 1, n)
    tt = repeat(reshape(t, 1, :), size(xx, 1), 1)

    defaults = Any["edgealpha", 0]

    # Plot the surface:
    if !transState
        h = _msurface!(ax, "surf", permutedims(xx), permutedims(tt), permutedims(uu),
                       defaults..., varargin...)
    else
        h = _msurface!(ax, "surf", permutedims(xx), permutedims(tt), uu, defaults...,
                       varargin...)
    end
    _mshading!(ax, "interp")

    ax.output = (h,)
    return ax
end

"""
    ax = Chebfun.surface([ax,] U, args...)

Port of @chebfun/surface.m: same as [`surf`](@ref).  (Not exported: Plots.jl
exports `surface`.)
"""
surface(ax::ChebAxes, u::AbstractChebfun, varargin...) = surf(ax, u, varargin...)

"""
    ax = surfc([ax,] U)   /   surfc([ax,] U, t, args...)

Port of @chebfun/surfc.m: as [`surf`](@ref), with a contour plot beneath the
surface (a `"contour"` object).  `ax.output = ([surface, contour],)`.
"""
function surfc(ax::ChebAxes, u::AbstractChebfun, varargin...)
    u, t, varargin, transState, n =
        _chebfun_surf_prepare(u, varargin, "surfc", "CHEBFUN:CHEBFUN:surf:numpts")

    if n == 1
        return waterfall(ax, u, t, varargin...)
    end

    # Convert to a quasimatrix:
    u = _chebfun_surf_quasi2cheb(u, "CHEBFUN:CHEBFUN:surfc:quasi",
                                 "SURF does not support quasimatrices.")

    # Get the data:
    data = plotData(u)
    uu = _pmat(data.yLine)
    xx = repeat(_pmat(data.xLine), 1, n)
    tt = repeat(reshape(t, 1, :), size(xx, 1), 1)

    defaults = Any["edgealpha", 0]

    # Plot the surface:
    if !transState
        h = _msurfc!(ax, permutedims(xx), permutedims(tt), permutedims(uu), defaults...,
                     varargin...)
    else
        h = _msurfc!(ax, permutedims(xx), permutedims(tt), uu, defaults..., varargin...)
    end
    _mshading!(ax, "interp")

    ax.output = (h,)
    return ax
end

"""
    ax = Chebfun.mesh([ax,] U)   /   mesh([ax,] U, t, args...)

Port of @chebfun/mesh.m: mesh plot of the array-valued CHEBFUN or
quasimatrix `U` on the grid points used to represent it (plotData point
data).  (Not exported: Makie exports `mesh`.)  `ax.output = (h,)`.
"""
function mesh(ax::ChebAxes, u::AbstractChebfun, varargin...)
    u, t, varargin, transState, n =
        _chebfun_surf_prepare(u, varargin, "mesh", "CHEBFUN:CHEBFUN:mesh:numpts")

    # Convert to a quasimatrix:
    u = _chebfun_surf_quasi2cheb(u, "CHEBFUN:CHEBFUN:mesh:quasi",
                                 "MESH does not support quasimatrices.")

    # Get the data:
    data = plotData(u)
    uu = _pmat(data.yPoints)
    xx = repeat(_pmat(data.xPoints), 1, n)
    tt = repeat(reshape(t, 1, :), size(xx, 1), 1)

    # Plot the surface:
    if !transState
        h = _msurface!(ax, "mesh", permutedims(xx), permutedims(tt), permutedims(uu),
                       varargin...)
    else
        h = _msurface!(ax, "mesh", permutedims(xx), permutedims(tt), uu, varargin...)
    end

    ax.output = (h,)
    return ax
end

"""
    ax = waterfall([ax,] U)   /   waterfall([ax,] U, t, args...)

Port of @chebfun/waterfall.m: waterfall plot of the array-valued CHEBFUN or
quasimatrix `U` (columns at the times `t`, default `1:n`): a semi-transparent
white surface (`"FaceAlpha"`, default 0.75, `"FaceColor"`, default `'w'`)
and the curves joined by thin edges, both as `"surface"` (MATLAB mesh)
objects.  Further options are passed to the edge mesh.
`ax.output = ([hSurface, hEdges],)`.
"""
function waterfall(ax::ChebAxes, u::AbstractChebfun, varargin...)
    varargin = collect(Any, varargin)

    # Some defaults:
    faceAlpha = 0.75
    faceColor = "w"

    # Parse inputs:
    k = 1
    while k <= length(varargin)
        if _mstrcmpi(varargin[k], "numpts")
            # This no longer does anything.
            deleteat!(varargin, k:k+1)
        elseif _mstrcmpi(varargin[k], "simple")
            # Note, this no longer does any thing. Simple is always true.
            deleteat!(varargin, k)
        elseif _mstrcmpi(varargin[k], "facealpha")
            faceAlpha = varargin[k+1]
            deleteat!(varargin, k:k+1)
        elseif _mstrcmpi(varargin[k], "facecolor")
            faceColor = varargin[k+1]
            deleteat!(varargin, k:k+1)
        elseif _mstrcmpi(varargin[k], "fill")
            deleteat!(varargin, k)
            cheb_warn("CHEBFUN:CHEBFUN:waterfall:fill",
                      "The 'fill' option is no longer supported.")
            warning_off("CHEBFUN:CHEBFUN:waterfall:fill")
        else
            k = k + 1
        end
    end
    nargin = length(varargin) + 1

    # Convert quasimatrix to an array-valued CHEBFUN.
    u = _asChebFun(quasi2cheb(u))

    # Deal with column vectors:
    isTrans = u.isTransposed
    if isTrans
        u = transpose(u)
    end

    n = numColumns(u)

    # Grab t if it is given, if not, default to linear:
    if nargin > 1 && _isnumarg(varargin[1]) && length(varargin[1]) == numColumns(u)
        t = Float64.(vec(collect(varargin[1])))
        deleteat!(varargin, 1)
    else
        t = collect(1.0:n)
    end

    # Some error checking:
    if length(t) != n
        cheb_error("CHEBFUN:CHEBFUN:waterfall:sizeT",
                   "Length of T should equal the number of quasimatrices in U")
    end
    if !isreal(u) || !all(isreal, t)
        cheb_warn("CHEBFUN:CHEBFUN:waterfall:imaginary",
                  "Imaginary parts of complex T and/or U arguments ignored")
        u = real(u)
        t = real.(t)
    end

    # Get the data:
    data = plotData(u)
    uu = copy(Matrix{Float64}(real.(_pmat(data.yLine))))

    # Repeat x and t for each column:
    xx = repeat(_pmat(data.xLine), 1, n)
    tt = repeat(reshape(t, 1, :), size(xx, 1), 1)

    # Mask the NaNs:
    mm = findall(isnan, vec(uu))
    uu[mm] = uu[mm .+ 1]
    uu[1] = uu[1] + eps()

    # If we're given a scalar, deal with it:
    if minimum(size(uu)) == 1
        xx = [xx xx]
        tt = [tt tt]
        uu = [uu uu]
        t = [t; t .+ 1]
    end

    # Store the state of HOLD:
    holdState = ishold(ax)

    # Plot the whitespace:
    h1 = _msurface!(ax, "mesh", permutedims(xx), permutedims(tt), permutedims(uu),
                    "EdgeColor", "none", "Facealpha", faceAlpha, "FaceColor", faceColor)
    hold(ax, true)

    # Intersperse with data NaNs to prevent fill:
    xx = repeat(xx, 1, 4)
    mid = repeat(reshape((t[1:end-1] .+ t[2:end]) ./ 2, 1, :), size(tt, 1), 1)
    NaNcol = NaN .* tt[:, end]
    tt = reshape([tt; tt .+ eps(); [mid NaNcol]; [tt[:, 2:end] .- eps() NaNcol]], size(xx))
    uu = reshape([uu; uu; NaN .* uu; [uu[:, 2:end] uu[:, end]]], size(xx))

    # Plot the edges:
    h2 = _msurface!(ax, "mesh", permutedims(xx), permutedims(tt), permutedims(uu),
                    varargin...)

    # Reset the HOLD state:
    if !holdState
        hold(ax, false)
    end

    ax.output = ([h1, h2],)
    return ax
end

"""
    F = cylinder(r)   /   X, Y, Z = cylinder(r; nargout=3)   /   ax = cylinder(r; nargout=0)

Port of @chebfun/cylinder.m: the surface of revolution of the CHEBFUN `r`
about the z-axis, as a CHEBFUN2V (`nargout=1`), as three CHEBFUN2 objects
(`nargout=3`) or plotted with SURF (`nargout=0`, returns the ChebAxes).
"""
function cylinder(r::ChebFun; nargout::Int = 1)
    d = [r.domain[1], r.domain[end], 0, 2 * pi]   # surface of revolution domain
    f = chebfun2((x, y) -> feval(r, x), d)
    u = chebfun2((u, v) -> u, d)
    v = chebfun2((u, v) -> v, d)
    F = vcat(f .* sin(v), f .* cos(v), u)         # surface of revolution.
    if nargout == 0
        return surf(F)  # plot
    elseif nargout == 1
        # return chebfun2v object
        return F
    else
        # return as a parameterisation.
        return F.components[1], F.components[2], F.components[3]
    end
end
