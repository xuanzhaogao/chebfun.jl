# Port of @chebop/solveivp.m.

"""
    u = solveivp(N, rhs[, pref[, displayInfo]])
    u, info = solveivp(N, rhs, ...; nargout = 2)
    u, v, ... = solveivp(N, rhs, ...; nargout = k)

Port of CHEBOP/SOLVEIVP: solve an initial (conditions in N.lbc) or final
(conditions in N.rbc) value problem by time stepping.  The problem is
converted to a first-order system with TREEVAR (`treeVar_toFirstOrder`) and
solved with `pref.ivpSolver` (`chebfun_ode113` by default, or
`chebfun_ode45`, `chebfun_ode15s`); tolerances `pref.ivpAbsTol`,
`pref.ivpRelTol`.  If `pref.ivpSolver` is not one of the CHEBFUN ODE
solvers, or the problem cannot be converted, `solvebvp` is called instead.
`N.maxnorm` stops the solver when the solution exceeds the given norm (the
rest of the solution is NaN).
"""
function solveivp(N::ChebOp, rhs = 0, pref = cheboppref(), varargin...; nargout::Int = 1)
    if rhs isa Union{ChebFun,Quasimatrix,AbstractChebMatrix}
        rdom = _chebop_domainof(rhs)
        if !(rdom[1] == N.domain[1] && rdom[end] == N.domain[end])
            cheb_error("CHEBFUN:CHEBOP:solveivp:domainMismatch",
                       "The domains of the CHEBOP and the right-hand side of the " *
                       "equation do not match.")
        end
    end
    pref === nothing && (pref = cheboppref())

    # Function for displaying information about the solution:
    displayInfo = isempty(varargin) ? chebop_displayIVPinfo : varargin[1]

    # Check for unbounded domains:
    if !all(isfinite.(N.domain))
        cheb_error("CHEBFUN:CHEBOP:solveivp:infDom",
                   "Solving IVPs on unbounded intervals is not supported.")
    end

    # Find what solver to use:
    solver = pref.ivpSolver
    if !_chebop_isChebfunODE(solver)
        # Global methods were selected: use SOLVEBVP.
        return solvebvp(N, rhs, pref, varargin...; nargout = nargout)
    end

    # Find out how many variables N operates on:
    nVars = numVars(N)

    # Are we working with the @(x,u) [diff(u{1}) + u{2}; ...] syntax?
    cellArg = nargin(N) == 2 && nVars > 1

    # Convert the ODE to a first order system (anonFun, the indices of the
    # solution components varIndex, the domain with breakpoints problemDom, the
    # coefficients of the highest order derivatives, and the diffOrders):
    local anonFun, varIndex, problemDom, coeffs, diffOrders
    try
        anonFun, varIndex, problemDom, coeffs, diffOrders =
            treeVar_toFirstOrder(N.op, rhs, N.domain, nVars, cellArg; nargout = 5)
    catch ME
        if ME isa ChebfunError && occursin(r"CHEBFUN:TREEVAR:.+:notSupported", ME.identifier)
            # The problem could not be reformulated: use the global method.
            return solvebvp(N, rhs, pref, varargin...; nargout = nargout)
        else
            rethrow()
        end
    end

    # Domain of the problem (with breakpoints from the operator):
    dom = munique([N.domain; Float64.(vec(collect(problemDom)))])

    # Create a zero CHEBFUN for evaluating the conditions:
    cheb0 = chebfun(x -> 0 * x, dom)

    # Evaluate the boundary conditions to obtain the initial values:
    if !_isemptyval(N.lbc)
        cheb0s = Any[cheb0 for k in 1:length(diffOrders)]
        if cellArg && _chebop_nargin(N.lbc) == 1
            bcEvalFun = N.lbc(cheb0s)
        else
            bcEvalFun = N.lbc(cheb0s...)
        end
        evalPoint = dom[1]
        odeDom = dom
        isIVP = 1
    else
        cheb0s = Any[cheb0 for k in 1:length(diffOrders)]
        if cellArg && _chebop_nargin(N.rbc) == 1
            bcEvalFun = N.rbc(cheb0s)
        else
            bcEvalFun = N.rbc(cheb0s...)
        end
        evalPoint = dom[end]
        odeDom = reverse(dom)
        isIVP = 0
    end

    # Check for vanishing coefficients of the highest order derivatives at the
    # initial point:
    vanishingCoeffs = false
    for coeff in coeffs
        if coeff isa Union{ChebFun,Quasimatrix}
            vanishingCoeffs = vanishingCoeffs || mtrue(feval(coeff, evalPoint) .== 0)
        else
            vanishingCoeffs = vanishingCoeffs || mtrue(coeff .== 0)
        end
    end
    if vanishingCoeffs
        cheb_error("CHEBFUN:CHEBOP:solveivp:zeroCoeffs",
                   "Time stepping methods do not support vanishing coefficients at " *
                   "the endpoint of the domain. Please use global methods instead.")
    end

    # Values of the conditions (the initial values are minus the conditions
    # evaluated at zero):
    if bcEvalFun isa Union{ChebFun,Quasimatrix}
        initVals = -vec(collect(feval(bcEvalFun, evalPoint)))
    elseif bcEvalFun isa AbstractChebMatrix
        initVals = -Float64[_chebop_fevalnum(b, evalPoint) for b in vec(bcEvalFun.blocks)]
    else
        initVals = -Float64[_chebop_fevalnum(b, evalPoint) for b in _chebop_adelements(bcEvalFun)]
    end

    # Check the number of conditions:
    if sum(diffOrders) != length(initVals)
        cheb_error("CHEBFUN:CHEBOP:solveivp:numConditions",
                   "The number of initial/final conditions does not match the\n" *
                   "differential order(s) appearing in the problem.")
    end

    # Sort the conditions so that they match the order of the variables of the
    # first order system:
    if isIVP == 1
        idx = treeVar_sortConditions(N.lbc, N.domain, diffOrders)
    else
        idx = treeVar_sortConditions(N.rbc, N.domain, diffOrders)
    end
    initVals = initVals[vec(collect(idx))]

    # Options for the ODE solver:
    opts = odeset("absTol", pref.ivpAbsTol, "relTol", pref.ivpRelTol)
    opts.happinessCheck = pref.happinessCheck
    opts.restartSolver = pref.ivpRestartSolver

    # Stop the solver if the maximum norm is exceeded:
    maxNorm = N.maxnorm
    if !_isemptyval(maxNorm) && !all(isinf.(maxNorm))
        mn = Float64.(vec(collect(maxNorm)))
        vi = vec(collect(varIndex))
        applyEventsFcn = (t, y) -> begin
            position = abs.(y[vi]) .- mn    # The value that we want to be zero
            isterminal = 1 .+ 0 .* mn       # Halt integration in all cases
            direction = zeros(length(mn))   # Approach from either direction
            (position, isterminal, direction)
        end
        opts.Events = applyEventsFcn
    end

    # Solve!
    t, y = solver(anonFun, odeDom, initVals, opts; nargout = 2)

    # Extract the solution components:
    y = extractColumns(y, vec(collect(varIndex)))

    # Return a CHEBMATRIX for systems:
    numColY = numColumns(y)
    if numColY > 1
        y = chebmatrix(y)
        y.blocks = reshape(y.blocks, numColY, 1)
    end

    info = MStruct()
    info.solver = solver

    # Display information about the solution:
    if lowercase(String(pref.display)) != "off"
        displayInfo(y, isIVP)
    end

    if !(y isa AbstractChebMatrix)
        return nargout <= 1 ? y : (y, info)
    end
    return _chebop_solveOutputs(y, info, nargout, "CHEBFUN:CHEBOP:solveivp:numberOfOutputs")
end
