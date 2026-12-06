# Port of the @chebfun static methods ode113.m, ode15s.m, ode45.m, ode78.m,
# ode89.m and the private static methods constructODEsol.m and odesol.m, and
# of the methods bvp4c.m and bvp5c.m.

"""
    y = chebfun_ode113(odefun, tspan, y0[, opts])
    t, y = chebfun_ode113(...; nargout = 2)

Port of CHEBFUN.ODE113: solve an initial-value problem with ODE113 and
convert the solution to a piecewise-defined CHEBFUN with one column per
solution component (default RELTOL 1e-6, as MATLAB's ODE113).  With
`nargout = 2`, `t` is the linear CHEBFUN on the domain.  `opts` is an ODESET
structure; the extra field `restartSolver` (default true) restarts the
solver at every breakpoint of `tspan`.
"""
Base.@nospecializeinfer chebfun_ode113(@nospecialize(varargin...); nargout::Int = 1) =
    chebfun_constructODEsol(ode113, varargin...; nargout = nargout)

"""
    y = chebfun_ode15s(odefun, tspan, y0[, opts])
    t, y = chebfun_ode15s(...; nargout = 2)

Port of CHEBFUN.ODE15S: as `chebfun_ode113`, with the stiff solver ODE15S.
"""
Base.@nospecializeinfer chebfun_ode15s(@nospecialize(varargin...); nargout::Int = 1) =
    chebfun_constructODEsol(ode15s, varargin...; nargout = nargout)

"""
    y = chebfun_ode45(odefun, tspan, y0[, opts])
    t, y = chebfun_ode45(...; nargout = 2)

Port of CHEBFUN.ODE45: as `chebfun_ode113`, with the Dormand-Prince solver
ODE45.
"""
Base.@nospecializeinfer chebfun_ode45(@nospecialize(varargin...); nargout::Int = 1) =
    chebfun_constructODEsol(ode45, varargin...; nargout = nargout)

"""
    y = chebfun_ode78(odefun, tspan, y0[, opts])
    t, y = chebfun_ode78(...; nargout = 2)

Solve a nonstiff initial-value problem with ODE78 and convert the solution
to a piecewise Chebfun with one column per solution component. With
`nargout = 2`, `t` is a linear Chebfun on the solution domain. Pass options
as an ODESET structure. The Chebfun approximation uses a default relative
tolerance of `1e-6`. The extra option `restartSolver` (default true) restarts
the solver at each breakpoint of `tspan`.
"""
Base.@nospecializeinfer chebfun_ode78(@nospecialize(varargin...); nargout::Int = 1) =
    chebfun_constructODEsol(ode78, varargin...; nargout = nargout)

"""
    y = chebfun_ode89(odefun, tspan, y0[, opts])
    t, y = chebfun_ode89(...; nargout = 2)

Solve a nonstiff initial-value problem with ODE89 and convert the solution
to a piecewise Chebfun with one column per solution component. With
`nargout = 2`, `t` is a linear Chebfun on the solution domain. Pass options
as an ODESET structure. The Chebfun approximation uses a default relative
tolerance of `1e-6`. The extra option `restartSolver` (default true) restarts
the solver at each breakpoint of `tspan`.
"""
Base.@nospecializeinfer chebfun_ode89(@nospecialize(varargin...); nargout::Int = 1) =
    chebfun_constructODEsol(ode89, varargin...; nargout = nargout)

"""
    y = chebfun_constructODEsol(solver, odefun, tspan, uinit[, opts])
    t, y = chebfun_constructODEsol(...; nargout = 2)

Port of the private static CHEBFUN.CONSTRUCTODESOL: call one of the ODE
solvers (`ode113`, `ode15s`, `ode45`, ...) and return a CHEBFUN.  If the
solver stopped at a terminal event (blow-up, see CHEBOP maxnorm), the
solution is extended by NaN up to the end of `tspan`.
"""
Base.@nospecializeinfer function chebfun_constructODEsol(
    solver, @nospecialize(odefun), tspan, uinit, varargin...; nargout::Int = 1)
    # Do we want to restart the solver at breakpoints?
    if length(varargin) > 0 && isfield(varargin[1], :restartSolver)
        restartSolver = mtrue(varargin[1].restartSolver)
    else
        restartSolver = true
    end
    tspan = Float64.(vec(collect(tspan)))

    if length(tspan) == 2 || !restartSolver
        # Just call the solver once:
        sol = solver(odefun, tspan, uinit, varargin...)

        # Did the solver stop early (because of an event)?
        if isfield(sol, :ie) && !isempty(sol.ie)
            oldEnd = tspan[2]
            tspan[2] = sol.xe[end] # Blowup time
            solFun = chebfun_odesol(sol, tspan, varargin...)
            # Extend by a NaN CHEBFUN up to the end of the interval:
            nanFun = chebfun(fill(NaN, 1, size(sol.y, 1)), [tspan[2], oldEnd])
            joinedFun = join(solFun, nanFun)
            if nargout == 1
                return joinedFun
            else
                timeFun = join(chebfun([tspan[1]; tspan[2]], [tspan[1], tspan[2]]),
                               chebfun([tspan[2]; oldEnd], [tspan[2], oldEnd]))
                return timeFun, joinedFun
            end
        else
            return chebfun_odesol(sol, tspan, varargin...; nargout = nargout)
        end
    else
        # Restart the solver at every breakpoint of TSPAN.
        numPieces = length(tspan) - 1
        eventDetectionOn = !isempty(varargin) && varargin[1] isa MStruct &&
                           !_isemptyval(odeget(varargin[1], "Events", nothing))
        sol = Vector{Any}(undef, numPieces)
        solverStopped = false
        k = 0
        for kk in 1:numPieces
            k = kk
            sol[k] = solver(odefun, tspan[k:k+1], uinit, varargin...)
            if eventDetectionOn && isfield(sol[k], :ie) && !isempty(sol[k].ie)
                # The solver bailed out because of an event.
                solverStopped = true
                break
            else
                # Update the initial condition:
                uinit = sol[k].y[:, end]
            end
        end
        if !solverStopped
            return chebfun_odesol(sol, tspan, varargin...; nargout = nargout)
        else
            oldEnd = tspan[end]
            tspan = tspan[1:k+1]
            tspan[end] = sol[k].xe[end] # Blowup time
            timeFun, solFun = chebfun_odesol(sol[1:k], tspan, varargin...; nargout = 2)
            nanFun = chebfun(fill(NaN, 1, size(sol[1].y, 1)), [tspan[end], oldEnd])
            joinedFun = join(solFun, nanFun)
            if nargout == 1
                return joinedFun
            else
                timeFun = join(timeFun, chebfun([tspan[2]; oldEnd], [tspan[2], oldEnd]))
                return timeFun, joinedFun
            end
        end
    end
end

"""
    y = chebfun_odesol(sol, dom[, opt])
    t, y = chebfun_odesol(sol, dom[, opt]; nargout = 2)

Port of the private static CHEBFUN.ODESOL: convert the solution structure
`sol` of an ODE/BVP solver (or a vector of them, one per subinterval) to a
CHEBFUN on `dom`, using DEVAL and tolerances taken from the solver options.
"""
function chebfun_odesol(sol, dom, opt = nothing; nargout::Int = 1)
    sols = sol isa AbstractVector ? collect(Any, sol) : Any[sol]
    sol1 = sols[1]

    # Determine the options used by the solver:
    if _isemptyval(opt) && isfield(sol1, :extdata) && isfield(sol1.extdata, :options)
        opt = sol1.extdata.options
    end
    if !_isemptyval(opt) && isfield(opt, :happinessCheck)
        checker = opt.happinessCheck
    else
        checker = cheboppref().happinessCheck
    end

    # Determine the vertical scale of the solution:
    ally = reduce(hcat, Any[s.y for s in sols])
    vscale = vec(mmaxdim(abs.(ally), 2))
    numCols = size(sol1.y, 1)

    # Evaluate solution at Chebyshev points by DEVAL:
    if length(sols) == 1
        devalFun = VecOp(x -> permutedims(deval(sol1, x)))
    else
        devalFun = Any[(s -> VecOp(x -> permutedims(deval(s, x))))(s) for s in sols]
    end

    # Find the tolerance used by the solver:
    relTol = fill(1e-6, numCols)         # Relative
    absTol = fill(1e-6, numCols)         # Absolute
    if !_isemptyval(opt)
        rt = getfield_default(opt, :RelTol, nothing)
        if rt !== nothing             # Relative tolerance given by user
            relTol = rt .* ones(numCols)
        end
        at = getfield_default(opt, :AbsTol, nothing)
        if at !== nothing             # Absolute tolerance given by user
            if length(at) == 1        # AbsTol might be vector or scalar
                absTol = at[1] .* ones(numCols)
            else
                absTol = Float64.(vec(collect(at)))
            end
        end
    end
    # Remove any zero solutions from the tolerance computation:
    idx = vscale .== 0
    relTol = relTol[.!idx]
    absTol = absTol[.!idx]
    vscale = vscale[.!idx]
    relTol = max.(relTol, absTol ./ vscale)
    if isempty(relTol)
        relTol = [eps()]
    end

    # Set CHEBFUN preferences:
    p = chebfunpref()
    p.techPrefs.chebfuneps = maximum(relTol) # Use the same tolerance for each column.
    p.techPrefs.happinessCheck = checker
    p.techPrefs.sampleTest = 0
    p.splitPrefs.splitMaxLength = 20000

    # Sort the domain (for final value problems):
    dom = Float64.(vec(collect(dom)))
    idxs = sortperm(dom)
    dom = dom[idxs]
    if idxs[1] > idxs[2] && devalFun isa AbstractVector
        devalFun = reverse(devalFun)
    end

    # Construct the CHEBFUN:
    y = with_warnings_off("CHEBFUN:CHEBFUN:constructor:notResolved") do
        y = chebfun(devalFun, dom, "novectorcheck", p)
        # If the result is not happy, try again with splitting on:
        if !y.funs[1].onefun.ishappy
            y = chebfun(devalFun, dom, "novectorcheck", p, "splitting", "on")
            if !all(f -> f.onefun.ishappy, y.funs)
                cheb_warn("CHEBFUN:CHEBFUN:odesol:notResolved",
                          "Function not resolved with splitting on, using " *
                          "$(p.splitPrefs.splitMaxLength) pts.")
            end
        end
        y
    end

    if nargout > 1
        t = chebfun(s -> s, y.domain)
        return t, y
    else
        return y
    end
end

"""
    y = bvp4c(odefun, bcfun, y0::ChebFun[, param][, opts])
    y, p = bvp4c(odefun, bcfun, y0, param, ...; nargout = 2)

Port of CHEBFUN/BVP4C: solve a boundary-value problem with BVP4C, using the
CHEBFUN `y0` as the initial guess (its domain is the interval), and return
the solution as a CHEBFUN (one column per component).  `param` is an initial
guess for unknown parameters (returned as the second output), `opts` a
BVPSET structure.  Default RELTOL 1e-6.
"""
Base.@nospecializeinfer bvp4c(@nospecialize(fun1), @nospecialize(fun2), y0::Union{ChebFun,Quasimatrix}, varargin...; nargout::Int = 1) =
    _chebfun_bvpXc(bvp4c, "bvp4c", fun1, fun2, y0, varargin...; nargout = nargout)

"""
    y = bvp5c(odefun, bcfun, y0::ChebFun[, param][, opts])
    y, p = bvp5c(odefun, bcfun, y0, param, ...; nargout = 2)

Port of CHEBFUN/BVP5C: as CHEBFUN/BVP4C, with the BVP5C solver.
"""
Base.@nospecializeinfer bvp5c(@nospecialize(fun1), @nospecialize(fun2), y0::Union{ChebFun,Quasimatrix}, varargin...; nargout::Int = 1) =
    _chebfun_bvpXc(bvp5c, "bvp5c", fun1, fun2, y0, varargin...; nargout = nargout)

Base.@nospecializeinfer function _chebfun_bvpXc(
    solver, name, @nospecialize(fun1), @nospecialize(fun2), y0, varargin...; nargout::Int = 1)
    # Parse inputs:
    params = Any[]
    opts = Any[]
    for t in varargin
        if t isa MStruct
            opts = Any[t]
        elseif isnumeric_op(t)
            params = Any[t]
        end
    end

    if !all(isfinite(y0))
        cheb_error("CHEBFUN:CHEBFUN:$(name):inf",
                   "$(uppercase(name))() does not currently support functions which diverge to infinity")
    end

    # Construct the initial guess:
    n = max(9, length(y0))
    dom = domain(y0)
    x = linspace(dom[1], dom[end], n)
    f = x -> feval(y0, x)
    init = bvpinit(x, f, params...)

    # Call the solver:
    sol = solver(fun1, fun2, init, opts...)

    # Convert the solution to a CHEBFUN:
    y = chebfun_odesol(sol, dom, opts...)
    if !isempty(params) && nargout > 1
        return y, sol.parameters
    end
    return y
end
