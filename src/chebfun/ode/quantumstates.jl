# Port of @chebfun/quantumstates.m and deflationFun.m.

"""
    d = quantumstates([ax,] V[, n][, h][, "noplot"])
    U, D = quantumstates(...; nargout = 2)
    ax = quantumstates(V[, n][, h]; nargout = 0)

Port of CHEBFUN/QUANTUMSTATES: eigenvalues `d` (sorted) and eigenfunctions
`U` (a 1 x n CHEBMATRIX; `D` the diagonal matrix of eigenvalues) of the
Schroedinger operator `L u = -h^2 u'' + V(x) u` on the domain of the
potential `V` (a CHEBFUN), with `u = 0` at both ends (periodic boundary
conditions if `V` is periodic).  Defaults: `n = 10` states, `h = 0.1`
(`quantumstates(V, n)` with integer `n`, `quantumstates(V, h)` with
non-integer `h`).

Plots the potential and eigenstates by default. Supply a `ChebAxes` as the
first argument to draw on it while returning the eigenvalues or eigenpairs.
With `nargout = 0`, returns the axes for inspection or rendering. With
numeric outputs and no supplied axes, displays the plot when a RecipesBase
backend such as Plots.jl is loaded. Pass `"noplot"` to skip plotting.
"""
quantumstates(varargin...; nargout::Int = 1) = _quantumstates(nothing, varargin, nargout)

quantumstates(ax::ChebAxes, varargin...; nargout::Int = 1) =
    _quantumstates(ax, varargin, nargout)

function _quantumstates(ax, varargin, nargout)
    nargin = length(varargin)
    last = varargin[nargin]
    noplot = (last isa AbstractString || last isa Symbol) && lowercase(String(last)) == "noplot"
    nargin1 = nargin                                   # no of input args
    if noplot
        nargin1 -= 1
    end
    V = varargin[1]                                    # potential function
    n = 10                                             # default no of states
    h = 0.1                                            # default constant
    if nargin1 == 3
        n = Int(varargin[2])
        h = varargin[3]
    end
    if nargin1 == 2
        v2 = varargin[2]
        if v2 == mround(v2)
            n = Int(v2)
        else
            h = v2
        end
    end

    xmin, xmax = domain(V; nargout = 2)                # domain of problem
    L = chebop([xmin, xmax])
    istrig = isPeriodicTech(V)                         # is the potential periodic?
    if istrig
        L.bc = "periodic"
    else
        L.lbc = 0
        L.rbc = 0
    end
    L.op = (x, u) -> -h^2 * diff(u, 2) + V .* u        # Schroedinger operator
    U, D = eigs(L, n, "sr"; nargout = 2)               # compute evals/efuns
    d = diag(D)                                        # vector of evals
    ii = msortperm(d)                                  # sort them
    d = d[ii]
    U = U isa AbstractChebMatrix ? chebmatrix(U.blocks[:, ii]) : extractColumns(U, ii)

    if !noplot
        axes = ax === nothing ? ChebAxes() : ax
        _quantumstates_plot!(axes, V, n, h, xmin, xmax, istrig, U, d)
        nargout == 0 && return axes
        if ax === nothing && applicable(RecipesBase.plot, axes)
            display(RecipesBase.plot(axes))
        end
    end

    if nargout == 2
        return U, Diagonal(d) |> Matrix
    else
        return d
    end
end

function _quantumstates_plot!(ax, V, n, h, xmin, xmax, istrig, U, d)
    holdState = ishold(ax)
    plot(ax, V, "k", "linewidth", 1, "jumpline", "-k")
    hold(ax, true)
    try
        _mtitle!(ax, @sprintf("h = %4g      %d eigenstates", h, n))
        ax.props.TitleFontSize = 12

        ymax = maximum(d)
        ymin = minimum(V)
        ydiff = ymax - ymin
        ymax += 0.2 * ydiff
        Vxmin, Vxmax = feval(V, xmin), feval(V, xmax)
        dx = 0.05 * (xmax - xmin)
        dy = 0.25 * ydiff / max(5, n)

        # The nonperiodic potential is taken to be infinite outside the domain.
        function plotwalls!()
            if !istrig
                if ymax > Vxmin
                    plot(ax, [xmin, xmin], [ymax, Vxmin], "k", "linewidth", 1)
                end
                if ymax > Vxmax
                    plot(ax, [xmax, xmax], [ymax, Vxmax], "k", "linewidth", 1)
                end
            end
        end
        plotwalls!()

        columns = U isa AbstractChebMatrix ? U.blocks : num2cell(U)
        W = map(eachindex(d)) do j
            state = columns[j]
            if !isreal(state)
                # The periodic eigensolver can give real modes a complex phase.
                # Choose the phase that maximizes the norm of the real part.
                phase = angle(sum(state .* state)) / 2
                state = real(cis(-phase) * state)
                state /= norm(state)
            end
            w = dy * state
            umm, _ = minandmax(w)
            if umm[2] < -umm[1]
                w = -w
            end
            w + d[j]
        end
        plot(ax, horzcat(W...), "linewidth", 1)

        # Redraw the potential and walls above the eigenfunctions.
        plot(ax, V, "k", "linewidth", 1, "jumpline", "-k")
        plotwalls!()
        _axset!(ax, "XLim", [xmin - dx, xmax + dx], "YLim", [ymin - dy, ymax])
    finally
        hold(ax, holdState)
    end
    return ax
end

"""
    out = deflationFun(Nu, u, r, p, alp, type)

Port of CHEBFUN/DEFLATIONFUN: wrapper for CHEBMATRIX/DEFLATIONFUN (the
deflated operator value `Nu * (1/prod ||u - r_k||^p + alp)`), converting
the CHEBFUN `r` of known solutions to a CHEBMATRIX.
"""
deflationFun(Nu::Union{ChebFun,Quasimatrix}, u, r::Union{ChebFun,Quasimatrix}, p, alp,
             type = "L2") = deflationFun(Nu, u, chebmatrix(r), p, alp, type)
