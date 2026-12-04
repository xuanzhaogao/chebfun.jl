"""
    ax = Chebfun.spy([ax,] N::ChebOp)

Draw the structure of a linear CHEBOP, using a diagonal for multiplication
blocks and a filled rectangle per subinterval for other nonzero blocks.
See `spy(linop(N))` for the discretization's sparsity pattern.
"""
spy(N::ChebOp) = _makie_render(spy(ChebAxes(), N))

function spy(ax::ChebAxes, N::ChebOp)
    A = linop(N)
    dom = A.domain
    domDiff = dom[end] - dom[1]
    wasHolding = ishold(ax)
    blocks = A.blocks
    for j in axes(blocks, 1), k in axes(blocks, 2)
        block = blocks[j, k]
        iszero(block) && continue
        xOffset = (k - 1) * domDiff
        yOffset = (j - 1) * domDiff
        if block.diffOrder == 0
            endpoints = dom[[end, 1]]
            _mplot!(ax, endpoints .+ xOffset, .-endpoints .- yOffset,
                    "linewidth", 3, "color", "b")
            hold(ax, true)
        else
            for l in 1:length(dom)-1
                _mfill!(ax, dom[[l+1, l, l, l+1]] .+ xOffset,
                        .-dom[[l+1, l+1, l, l]] .- yOffset, "b", "edgecolor", "b")
                hold(ax, true)
            end
        end
    end
    _axset!(ax, "XTick", [], "YTick", [])
    if !wasHolding
        hold(ax, false)
        _axset!(ax, "DataAspectRatio", [1, 1, 1],
                "XLim", _axautolim(ax, :X), "YLim", _axautolim(ax, :Y))
    end
    ax.output = ()
    return ax
end

"""
    ax = quiver([ax,] N, [xmin xmax ymin ymax], options...)

Draw the phase plane (for a scalar second
order ODE or a system of two first-order ODEs) or slope field (scalar first
order ODE) of the CHEBOP `N` on the given axis limits. Options include
`"normalize"` (false), `"xpts"` (20), `"ypts"` (20), `"scale"` (1), and
line specifications. A nonpositive scale disables automatic scaling.
Markers specified in a LineSpec suppress arrowheads. The quiver object is
stored in `ax.output`.
"""
quiver(N::ChebOp, varargin...) = _makie_render(quiver(ChebAxes(), N, varargin...))

function quiver(ax::ChebAxes, N::ChebOp, varargin...)
    # Default values:
    scale = 1
    normalize = false
    xpts = 20
    ypts = 20
    axisLims = [-1, 1, -1, 1]

    args = collect(Any, varargin)
    if !isempty(args) && isnumeric_op(args[1]) && length(args[1]) == 4
        axisLims = vec(collect(args[1]))
        deleteat!(args, 1)
    end

    # Parse the options:
    linespec = Any[]
    while !isempty(args)
        if !(args[1] isa AbstractString || args[1] isa Symbol) &&
                !(length(args) > 1 && isnumeric_op(args[2]))
            cheb_error("followpath:inputArgument", "Incorrect options input arguments")
        end
        throwAwayLength = 2
        name = args[1] isa AbstractString || args[1] isa Symbol ? lowercase(String(args[1])) : ""
        if name == "normalize"
            normalize = mtrue(args[2])
        elseif name == "xpts"
            xpts = Int(args[2][1])
        elseif name == "ypts"
            ypts = Int(args[2][1])
        elseif name == "scale"
            scale = args[2]
        else
            isopt(v) = (v isa AbstractString || v isa Symbol) &&
                       lowercase(String(v)) in ("normalize", "xpts", "ypts", "scale")
            nextOption = findfirst(isopt, args)
            nextOption === nothing && (nextOption = length(args) + 1)
            append!(linespec, args[1:nextOption-1])
            throwAwayLength = nextOption - 1
        end
        deleteat!(args, 1:throwAwayLength)
    end

    xl = Float64.(axisLims[1:2])
    yl = Float64.(axisLims[3:4])

    # Convert the ODE to a first order system:
    firstOrderFun, _, _, _, diffOrd = treeVar_toFirstOrder(N.op, 0, N.domain)
    diffOrd = vec(collect(diffOrd))
    # (MATLAB counts the ';' in the string of the first order system.)
    if sum(diffOrd) - 1 > 2
        cheb_error("CHEBFUN:CHEBOP:quiver:tooHighOrder",
                   "The ODE passed to chebop/quiver must either be a scalar, second " *
                   "order ODE or a system of two first order equations.")
    end

    # Grid:
    y1 = linspace(xl[1], xl[end], xpts)
    y2 = linspace(yl[1], yl[end], ypts)
    x = [a for b in y2, a in y1]   # meshgrid
    y = [b for b in y2, a in y1]
    u = zeros(size(x))
    v = zeros(size(x))
    t = 0.0

    if length(diffOrd) == 1 && diffOrd[1] == 1   # Slope field
        for i in eachindex(x)
            res = firstOrderFun(x[i], [y[i]])
            u[i] = 1
            v[i] = real(res[1])
        end
    else                                         # Phase plane
        for i in eachindex(x)
            res = firstOrderFun(t, [x[i]; y[i]])
            u[i] = real(res[1])
            v[i] = real(res[2])
        end
    end

    if normalize
        nrm = sqrt.(u .^ 2 + v .^ 2)
        u = u ./ nrm
        v = v ./ nrm
    end

    h = _mquiver!(ax, x, y, u, v, linespec...)
    if scale <= 0
        h.AutoScale = "off"
    else
        h.AutoScaleFactor = scale
    end
    _axset!(ax, "XLim", xl, "YLim", yl)
    ax.output = (h,)
    return ax
end
