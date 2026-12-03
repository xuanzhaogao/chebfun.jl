quantumstates(ax::ChebAxes, varargin...; nargout::Int = 1) =
    _quantumstates(ax, varargin, nargout)

function _quantumstates_plot(ax::Union{Nothing,ChebAxes}, V, n, h, xmin, xmax, istrig, U, d, nargout)
    axes = ax === nothing ? ChebAxes() : ax
    _quantumstates_plot!(axes, V, n, h, xmin, xmax, istrig, U, d)
    if nargout != 0 && ax === nothing && applicable(RecipesBase.plot, axes)
        display(RecipesBase.plot(axes))
    end
    return axes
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
