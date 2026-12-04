# --------------------------------------------------------------- scribble2 --

function _scribble2_plot(f::ChebFun2)
    x = linspace(-1, 1, 200)
    xx = repeat(reshape(x, 1, :), length(x), 1)
    yy = repeat(x, 1, length(x))
    C, D, R = cdr(f; nargout = 3)
    C = feval(C, x)
    R = feval(R, x)
    frames = ChebAxes[]
    r = rank(f)
    for rk in 1:r
        use = rk
        if rk == 11
            use = 10
        end
        if rk == 16
            use = 15
        end
        g = C[:, 1:use] * D[use, use] * R[:, 1:use]'
        ax = ChebAxes()
        _newplot!(ax)
        c = _gobject("contour"; XData = xx, YData = yy, ZData = g,
                     LevelList = collect(0.35:0.05:0.85), LineStyle = "-", LineWidth = 0.5,
                     LineColor = "flat", ZLocation = "zmin", DisplayName = "",
                     Visible = "on", HandleVisibility = "on")
        _addchildren!(ax, [c])
        ax.props.Visible = "off"
        _mtitle!(ax, @sprintf("Rank = %u", rk))
        push!(frames, ax)
    end
    return frames
end

# ---------------------------------------------------------------- cheblogo --

function _cheblogo_plot(f::ChebFun)
    x = chebfun(x -> x, domain(f))
    ax = ChebAxes()

    # Plot the shadow:
    plot(ax, x + 0.015, f - 0.075, "color", 0.7 .* [1, 1, 1], "LineWidth", 5)
    hold(ax, true)

    # Plot the curve:
    plot(ax, f, "b", "LineWidth", 5)

    # Plot the text:
    t = -cos.(pi .* collect(2:8) ./ 10) .* 0.99    # cheb extrema (tweaked)
    y = 0 .* t
    h = _mtext!(ax, t, y, [string(ch) for ch in "chebfun"], "FontSize", 28,
                "hor", "cen", "vert", "mid")

    # (MATLAB chooses the font Rockwell, Luxi Serif or Times if available.)

    # Adjust the window size, etc.:
    _axset!(ax, "XLim", [-1.05, 1], "YLim", [-1.8, 1.8])
    ax.props.Visible = "off"
    hold(ax, false)
    ax.output = (h,)
    return ax
end

"""
    ax = cheb2logo()

Port of cheb2logo.m: the (unofficial) Chebfun2 logo: the surface between the
Chebfun logo curve and its copy shifted by 2, with the letters of "chebfun"
and "two", returned as a `ChebAxes`.  (`ax.output = (h,)` holds the text
objects of the first, discarded, figure, as in MATLAB.)
"""
function cheb2logo()
    LW = "LineWidth"
    FS = "FontSize"
    dom = [-1, 0.957]
    ax0 = ChebAxes()
    f = restrict(chebpoly(10), dom)
    plot(ax0, f, LW, 5)
    hold(ax0, true)
    t = -cos.(pi .* collect(2:8) ./ 10) .* 0.99  # Chebyshev extrema (tweaked).
    y = 0 .* t
    chebchars = [string(ch) for ch in "chebfun"]
    h = _mtext!(ax0, t, y, chebchars, FS, 28, "hor", "cen", "vert", "mid")
    _axset!(ax0, "XLim", [-1.02, 1.2], "YLim", [-1.5, 3])
    x = chebfun(x -> x, dom)
    plot(ax0, x + 0.2, f + 2, LW, 5)
    hold(ax0, true)
    f2 = f + 2
    x2 = x + 0.2
    xx = linspace(dom[1], dom[2], 1000)
    fxx = vec(feval(f, xx))
    f2xx = vec(feval(f2, xx))
    ff = [fxx f2xx]

    # (MATLAB: close all, and a new figure.)
    ax = ChebAxes()
    _msurface!(ax, "surf", repeat([0 1], length(xx), 1), -[xx xx], ff)
    _mshading!(ax, "interp")
    ax.props.Colormap = "winter"
    fs = 18
    h1 = _mtext!(ax, y, -t, chebchars, FS, fs, "hor", "cen", "vert", "mid")
    ax.props.View = [-74.5, -32.0]
    t = linspace(t[1], t[end], length(t))
    h2 = _mtext!(ax, 0.5 .* (t .+ 1) .- 0.05, -y .- 0.98, (t .+ 1) .- 0.23,
                 fill("", length(t)), FS, fs, "hor", "cen", "vert", "mid", "Rotation", 10)
    t = t[2:4]
    h3 = _mtext!(ax, 0.5 .* (t .+ 1) .- 0.02, -y[1:3] .- 1, (t .+ 1) .+ 0.028,
                 [string(ch) for ch in "two"], FS, fs, "hor", "cen", "vert", "mid",
                 "Rotation", 10)
    ax.props.View = [-72.5, -20.0]
    ax.props.Visible = "off"
    hold(ax, true)
    Cl = [0.2, 0.2, 1]
    lw = 3
    _mplot!(ax, 0 .* xx, -xx, fxx, LW, lw, "Color", Cl; dim3 = true)
    _mplot!(ax, 0 .* xx .+ 1, -xx, f2xx, "b", LW, lw, "Color", Cl; dim3 = true)
    _mplot!(ax, [0, 1], -dom[2] .* [1, 1], fxx[end] .+ [0, 2], "b", LW, lw, "Color", Cl;
            dim3 = true)
    _mplot!(ax, [0, 1], [1, 1], [1, 3], "b", LW, lw, "Color", Cl; dim3 = true)
    ax.props.Colormap = [1 1 1; 0.5 0.5 0.5]
    # (MATLAB sets the font Rockwell if available.)
    _axset!(ax, "xlim", [-0.1, 1])
    hold(ax, false)
    ax.output = (h,)
    return ax
end

# -------------------------------------------------------------- phaseplot ---

# MATLAB hsv(m) colormap.
function _matlab_hsv(m::Integer)
    h = collect(0:m-1) ./ m
    rgb = zeros(m, 3)
    for k in 1:m
        hk = 6 * h[k]
        i = floor(Int, hk)
        fr = hk - i
        p, q, tt = 0.0, 1 - fr, fr
        rgb[k, :] = i == 0 ? [1, tt, p] : i == 1 ? [q, 1, p] : i == 2 ? [p, 1, tt] :
                    i == 3 ? [p, q, 1] : i == 4 ? [tt, p, 1] : [1, p, q]
    end
    return rgb
end

"""
    ax = phaseplot(f)   /   phaseplot(f, [a, b, c, d])   /   phaseplot(f, "classic")
    ax = phaseplot(f, "caxis", [theta, theta + 2pi])

Port of phaseplot.m: phase portrait of the complex function `f` (a Julia
function, evaluated pointwise, or a CHEBFUN) on a 500 x 500 grid of the box
`[a, b] x [c, d]` (default `[-1, 1, -1, 1]`, or the domain of a CHEBFUN):
a surface at height -1 coloured by `arg f(z)` (`CData`, smoothed unless
`"classic"`), with an `hsv` colormap (`ax.props.Colormap`, 600 x 3) and
viewed from above.  Pass `ax::ChebAxes` first to draw into existing axes
(with `hold`, its limits are used).
"""
phaseplot(f, varargin...) = _makie_render(phaseplot(ChebAxes(), f, varargin...))

function phaseplot(axes::ChebAxes, f, varargin...)
    nargin = 1 + length(varargin)
    ## Parse inputs
    classic = false                  # default: smoothed colors
    j = 1
    theta = -pi
    ax = nothing
    while j < nargin
        j = j + 1
        v = varargin[j-1]
        if !_isstr(v)
            ax = Float64.(vec(collect(v)))   # user specifies axes
        elseif _mstr(v) == "classic"
            classic = true                     # user requests classic color scheme
        elseif _mstr(v) == "caxis" && j < nargin
            theta = Float64(varargin[j][1])   # user requests caxis
            j = j + 1
        else
            cheb_error("PHASEPLOT:inputs", "Unrecognized input")
        end
    end

    ## Determine axes
    if ax === nothing
        if ishold(axes)
            ax = [get(axes, "xlim"); get(axes, "ylim")]
        elseif f isa AbstractChebfun
            d = domain(f)
            ax = [d; d]
        else
            ax = [-1.0, 1.0, -1.0, 1.0]
        end
    end

    ## Produce the phase plot
    x = linspace(ax[1], ax[2], 500)
    y = linspace(ax[3], ax[4], 500)
    xx = repeat(reshape(x, 1, :), length(y), 1)
    yy = repeat(y, 1, length(x))
    zz = complex.(xx, yy)
    if classic
        phi = t -> t
    else
        phi = t -> t .- 0.5 .* cos.(1.5 .* t) .^ 3 .* sin.(1.5 .* t)
    end
    fz = f isa AbstractChebfun ? feval(f, zz) : f.(zz)
    cdata = mod.(phi(angle.(fz) .- pi) .+ pi .- theta, 2 * pi) .+ theta
    h = _msurface!(axes, "surf", real.(zz), imag.(zz), -ones(size(zz)), cdata)
    _mset!(h, "EdgeColor", "none")
    _axset!(axes, "CLim", [theta, theta + 2 * pi])
    map = _matlab_hsv(600)
    shift_map = Int(mround(600 * mod(theta, 2 * pi) / (2 * pi)))
    map = circshift(map, (-shift_map, 0))
    axes.props.Colormap = map
    axes.props.View = [0.0, 90.0]
    if !ishold(axes)
        _axset!(axes, "XLim", ax[1:2], "YLim", ax[3:4])
        if ax[2] - ax[1] == ax[4] - ax[3]
            _axset!(axes, "PlotBoxAspectRatio", [1, 1, 1])    # axis square
        else
            _axset!(axes, "DataAspectRatio", [1, 1, 1])       # axis equal
        end
    end
    if !classic
        # transparency makes it less harsh
        for hh in axes.children
            hh.Type in ("surface", "patch") && (hh.FaceAlpha = 0.8)
        end
    end
    _mgrid!(axes, "off")
    axes.output = (h,)
    return axes
end

# --------------------------------------------------------------- chebsnake --

"""
    chebsnake(nodes="cheby", alpha=1)

Port of chebsnake.m: the Chebfun snake game.  The game needs an interactive
figure with keyboard callbacks and sound, which Julia does not have: this
function throws `CHEBFUN:chebsnake:interactive`.  The computational kernel
(the snake curve interpolating the nodes) is `_chebsnake_snake`.
"""
function chebsnake(nodes = "cheby", alpha = 1)
    cheb_error("CHEBFUN:chebsnake:interactive",
               "CHEBSNAKE is an interactive game (keyboard callbacks, animation and " *
               "sound) and is not available in Julia.")
end

"""
    chebsnake2(f=nothing, nodes="cheby", alpha=1)

Port of chebsnake2.m: the Chebfun2 snake game; interactive, not available in
Julia (throws `CHEBFUN:chebsnake2:interactive`).
"""
function chebsnake2(f = nothing, nodes = "cheby", alpha = 1)
    cheb_error("CHEBFUN:chebsnake2:interactive",
               "CHEBSNAKE2 is an interactive game (keyboard callbacks, animation and " *
               "sound) and is not available in Julia.")
end

# The snake of chebsnake.m through the (complex) node values y:
# nodes = 1: Chebyshev interpolant, 2: Floater-Hormann rational interpolant
# in equispaced points (values on 5*length(y) equispaced points), 0:
# polynomial interpolant in equispaced points.
function _chebsnake_snake(y::AbstractVector, nodes::Integer)
    y = ComplexF64.(collect(y))
    if nodes == 1
        return chebfun(y)
    elseif nodes == 2
        fhd = min(ceil(Int, 0.4 * sqrt(length(y))), 4)
        yy = linspace(-1, 1, 5 * length(y))
        xx = linspace(-1, 1, length(y))
        ww = _chebsnake_fhweights(length(y) - 1, fhd)
        return bary(yy, y, xx, ww)
    else
        yy = linspace(-1, 1, length(y))
        return polyfit(yy, y, length(y) - 1, domain([-1, 1]))
    end
end

# Weights for Floater-Hormann interpolation.
function _chebsnake_fhweights(n::Integer, fhd::Integer)
    w = zeros(n + 1)
    for l in 0:n
        ji = max(l - fhd, 0)
        jf = min(l, n - fhd)
        sumcoeff = zeros(jf - ji + 1)
        for i in ji:jf
            sumcoeff[i-ji+1] = binomial(fhd, l - i)
        end
        w[l+1] = (-1)^(l - fhd) * sum(sumcoeff)
    end
    return w
end
