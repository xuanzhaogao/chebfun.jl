# Port of @chebop/mldivide.m, solvebvp.m, solvebvpLinear.m,
# solvebvpNonlinear.m and dampingErrorBased.m.

# Right-hand sides of N \ rhs: numbers, numeric arrays, CHEBFUNs, CHEBMATRIX.
const _ChebopRHS = Union{Number,AbstractArray{<:Number},AbstractChebfun,AbstractChebMatrix}

"""
    u = N \\ rhs
    u = mldivide(N, rhs[, pref[, displayInfo]])
    u, info = mldivide(N, rhs, ...; nargout = 2)
    u, v, ... = mldivide(N, rhs, ...; nargout = k)

Port of CHEBOP/MLDIVIDE: solve `N(u) = rhs` with the boundary conditions of
the CHEBOP `N`.  Initial (final) value problems -- conditions only in N.lbc
(N.rbc) -- are solved by time stepping (`solveivp`) when
`pref.ivpSolver` is one of the CHEBFUN ODE solvers (`chebfun_ode113`, the
default, `chebfun_ode45`, `chebfun_ode15s`); otherwise, and for all other
problems, the global spectral method `solvebvp` is used.

Outputs as in MATLAB: a CHEBFUN for scalar problems, a CHEBMATRIX for
systems (or the components with `nargout = number of unknowns`, and the
info structure as an additional output).
"""
function mldivide(N::ChebOp, rhs::_ChebopRHS, varargin...; nargout::Int = 1)
    # Are we dealing with an initial value problem?
    isIVP = (!_isemptyval(N.lbc) && _isemptyval(N.rbc) && _isemptyval(N.bc)) ||
            (_isemptyval(N.lbc) && !_isemptyval(N.rbc) && _isemptyval(N.bc))

    # Use the CHEBOPPREF passed (if any):
    if isempty(varargin)
        pref = cheboppref()
    else
        pref = varargin[1]
    end

    if isIVP && _chebop_isChebfunODE(pref.ivpSolver)
        return solveivp(N, rhs, pref, varargin[2:end]...; nargout = nargout)
    else
        return solvebvp(N, rhs, varargin...; nargout = nargout)
    end
end
Base.:\(N::ChebOp, rhs::_ChebopRHS) = mldivide(N, rhs)

# MATLAB: ~isempty(strfind(func2str(pref.ivpSolver), 'chebfun.ode')).
function _chebop_isChebfunODE(solver)
    solver isa Function || return false
    return startswith(String(nameof(solver)), "chebfun_ode")
end

"""
    u = solvebvp(N, rhs[, pref][, displayInfo])
    u, info = solvebvp(N, rhs, ...; nargout = 2)

Port of CHEBOP/SOLVEBVP: solve the BVP `N(u) = rhs` with a global spectral
method (Newton iteration for nonlinear problems; the linearization is
computed by automatic differentiation with ADCHEBFUN).  `pref` is a
CHEBOPPREF (discretization, tolerances, damping, display, ...);
`displayInfo` a function controlling the output (default
`chebop_displayInfo`).  `info` is an MStruct with fields `error`,
`normDelta`, `isLinear` (and `converged` for nonlinear problems).
"""
function solvebvp(N::ChebOp, rhs, varargin...; nargout::Int = 1)
    # Parse inputs:
    pref, displayInfo = _chebop_solvebvp_parseInputs(varargin...)

    # Find out how many variables N operates on:
    nVars = numVars(N)

    # Support single input argument for autonomous scalar problems:
    N = copy(N)
    if nargin(N) == 1
        op1 = N.op
        N.op = (x, u) -> op1(u)
    end

    # Store the domain we're working with.
    dom = N.domain

    # Create an initial guess if none is passed
    if _isemptyval(N.init)
        # Initialise a zero CHEBFUN:
        zeroFun = chebfun(0, dom)
        # Wrap in a cell and call repmat() to get correct dimensions
        u0 = chebmatrix(reshape(Any[zeroFun for k in 1:nVars], :, 1))
    else
        u0 = N.init
        # Ensure that N.init is a CHEBMATRIX, not a CHEBFUN:
        if u0 isa ChebFun
            u0 = chebmatrix(u0)
        end
    end

    # Initialise the independent variable:
    x = chebfun(t -> t, dom)

    # Linearize and attach preferences.
    L, residual, isLinear = linearize(N, u0, x; nargout = 3)

    # Check that we have boundary conditions if the problem has derivatives:
    maxDiffOrder = maximum(L.diffOrder)
    if maxDiffOrder > 0 && _isemptyval(N.lbc) && _isemptyval(N.rbc) && _isemptyval(N.bc)
        cheb_error("CHEBFUN:CHEBOP:solvebvp:bcEmpty",
                   "Boundary conditions must be provided.")
    end

    # Turn off the bcConcat warning if it was issued during linearization:
    bcConcatID = "CHEBFUN:CHEBOP:linearize:bcConcat"
    bcConcatState = warning_state(bcConcatID)
    _, lastwarnID = lastwarn()
    if lastwarnID == bcConcatID
        warning_off(bcConcatID)
    end

    try
        # Check the dimensions of the residual and the right hand side:
        numRow, numCol = _chebop_size(residual)
        if isnumeric_op(rhs)
            szr = _chebop_numsize(rhs)
            if !(szr[1] == numRow && szr[2] == numCol) && maximum(szr) > 1
                if szr[1] == numCol && szr[2] == numRow
                    cheb_warn("CHEBFUN:CHEBOP:solvebvp:vertcat1",
                              "Please concatenate the right-hand side of the BVP " *
                              "vertically. Transposing.")
                    rhs = permutedims(_chebop_asmat(rhs))
                else
                    cheb_error("CHEBFUN:CHEBOP:solvebvp:rhs",
                               "The right-hand side does not match the output dimensions " *
                               "of the operator.")
                end
            end
            # Convert the RHS to a CHEBFUN or a CHEBMATRIX:
            rhs = _chebop_num2fun(rhs, residual)
        elseif rhs isa Union{ChebFun,Quasimatrix} && numColumns(rhs) > 1
            rhs = chebmatrix(reshape(collect(Any, vec(mat2cell(rhs))), :, 1))
            cheb_warn("CHEBFUN:CHEBOP:solvebvp:vertcat2",
                      "Please use vertical concatenation for the right-side data.")
        end

        # Do the same for the initial guess:
        if isnumeric_op(u0)
            szu = _chebop_numsize(u0)
            if !(szu[1] == numRow && szu[2] == numCol)
                if szu[1] == numCol && szu[2] == numRow
                    cheb_warn("CHEBFUN:CHEBOP:solvebvp:vertcat3",
                              "Please concatenate the initial guess of the solution for " *
                              "the BVP vertically. Transposing.")
                    u0 = permutedims(_chebop_asmat(u0))
                else
                    cheb_error("CHEBFUN:CHEBOP:solvebvp:init",
                               "Initial guess does not match output dimensions of operator.")
                end
            end
            u0 = _chebop_num2fun(u0, residual)
        end

        # Determine the discretization.
        lengthDom = max(max(length(L.domain), length(_chebop_domainof(rhs))),
                        length(_chebop_domainof(u0)))
        pref = determineDiscretization(N, lengthDom, pref)

        # Determine the TECH used by the discretization.
        tech = returnTech(pref.discretization)
        isPeriodic = isPeriodicTech(tech())

        # If the discretization uses periodic functions, then clear the
        # periodic boundary condition:
        if isPeriodic
            N, L = clearPeriodicBCs(N, L)
            # Convert the initial guess to a TRIGTECH.
            u0 = changeTech(u0, tech)
        end

        # Solve:
        if all(isLinear)
            # Call solver method for linear problems.
            rhs = rhs - residual
            if isPeriodic
                rhs = changeTech(rhs, tech)
            end
            u, info = solvebvpLinear(L, rhs, N.init, pref, displayInfo)
        else
            # [TODO]: Switch between residual and error oriented Newton
            # methods.

            # Create initial guess which satisfies the linearised boundary
            # conditions:
            if _isemptyval(N.init)
                if !isPeriodic
                    # Find a new initial guess that satisfies the BCs of L.
                    u0 = fitBCs(L, pref)
                end
                # Linearize about the new initial guess. If we are working
                # with parameter dependent problems, and did not get an
                # initial condition passed, we might have to update the
                # initial guess so that it has the correct mix of CHEBFUNs
                # and scalars.
                L, residual, isLinear, u0 = linearize(N, u0, x; nargout = 4)
            end

            if isPeriodic
                if rhs isa ChebFun
                    rhs = chebmatrix(changeTech(rhs, tech))
                elseif rhs isa AbstractChebMatrix
                    rhs = changeTech(rhs, tech)
                end
            end

            # Call solver method for nonlinear problems.
            u, info = solvebvpNonlinear(N, rhs, L, u0, residual, pref, displayInfo)
            # Simplify the result
            u = simplify(u, pref.bvpTol)
        end

        # Return a real solution if the imaginary part is negligible:
        if isPeriodic
            normImag = f -> norm(imag(f), Inf)
            if maximum(normImag(b) for b in u.blocks) < maximum(pref.bvpTol .* vscale(u))
                u = real(u)
            end
        end

        # Return the linearity information as well:
        info.isLinear = isLinear

        return _chebop_solveOutputs(u, info, nargout, "CHEBFUN:CHEBOP:solvebvp:numberOfOutputs")
    finally
        warning_set(bcConcatID, bcConcatState)
    end
end

# Port of the varargout handling of SOLVEBVP / SOLVEIVP.
function _chebop_solveOutputs(u, info, nargout, errid)
    if !(u isa AbstractChebMatrix)
        return nargout <= 1 ? u : (u, info)
    end
    if size(u) == (1, 1)
        return nargout <= 1 ? u.blocks[1] : (u.blocks[1], info)
    elseif nargout == 1
        return u
    elseif nargout == size(u, 1)
        return deal(u; nargout = nargout)
    elseif nargout == size(u, 1) + 1
        return (deal(u; nargout = nargout - 1)..., info)
    else
        cheb_error(errid, "Incorrect number of outputs.")
    end
end

# MATLAB size() of a residual (CHEBFUN: [Inf, numColumns]; CHEBMATRIX: size
# of the block array).
_chebop_size(r::AbstractChebMatrix) = size(r)
_chebop_size(r::Union{ChebFun,Quasimatrix}) = size(r)
_chebop_size(r::Number) = (1, 1)
_chebop_size(r::AbstractVector) = (length(r), 1)
_chebop_size(r::AbstractMatrix) = size(r)
_chebop_numsize(r::Number) = (1, 1)
_chebop_numsize(r::AbstractVector) = (length(r), 1)
_chebop_numsize(r::AbstractMatrix) = size(r)
_chebop_asmat(r::Number) = fill(r, 1, 1)
_chebop_asmat(r::AbstractVector) = reshape(r, :, 1)
_chebop_asmat(r::AbstractMatrix) = r

# MATLAB `rhs = rhs + 0*residual` for numeric RHS.
function _chebop_num2fun(r, residual)
    if residual isa AbstractChebMatrix
        if r isa Number
            return r + 0 * residual
        end
        return chebmatrix(_cm_num2cell(_chebop_asmat(r))) + 0 * residual
    else
        return (r isa Number ? r : r[1]) + 0 * residual
    end
end

_chebop_domainof(f::Union{ChebFun,AbstractChebMatrix,LinBlock}) = f.domain
_chebop_domainof(f::Quasimatrix) = f.columns[1].domain
_chebop_domainof(f) = Float64[]

function _chebop_solvebvp_parseInputs(varargin...)
    # Initialise:
    pref = nothing
    displayInfo = nothing
    for v in varargin
        if v isa AbstractString || v isa Symbol
            cheb_warn("CHEBFUN:CHEBOP:solvebvp:stringInput",
                      "String inputs to SOLVEBVP are deprecated.")
        elseif v isa ChebopPref
            pref = v
        elseif v isa Function
            displayInfo = v
        elseif v === nothing
            # (MATLAB [] placeholders)
        else
            cheb_error("CHEBFUN:CHEBOP:solvebvp",
                       "Unknown input of type $(typeof(v)) to SOLVEBVP.")
        end
    end
    # If no preferences passed, use the current chebopprefs:
    if pref === nothing
        pref = cheboppref()
    end
    # If no DISPLAYINFO function was passed, use the default
    # CHEBOP.DISPLAYINFO.
    if displayInfo === nothing
        displayInfo = chebop_displayInfo
    end
    return pref, displayInfo
end

"""
    u, info = solvebvpLinear(L, rhs, Ninit, pref, displayInfo)

Port of the static CHEBOP.SOLVEBVPLINEAR: solve a linear BVP posed with a
CHEBOP (after linearization).  `L` is the LINOP (with the constraints in the
form B*u + b = 0), `rhs` the right-hand side minus the affine part, and
`Ninit` the initial guess (the solution is returned relative to it).
"""
function solvebvpLinear(L, rhs, Ninit, pref = cheboppref(), displayInfo = nothing)
    # Linear case is simple.

    # Constraints: we have B*u + b = 0 from the linearization, but linsolve
    # needs B*u = -b.
    L = copy(L)
    L.constraint = -L.constraint

    # Solve the linear problem:
    del = linsolve(L, rhs, pref)

    # Need to add the initial guess if it was nonzero:
    if !_isemptyval(Ninit)
        u = Ninit + del
        u = simplify(u)
    else
        u = del
    end

    # Norm of residual:
    normRes = norm(L * u - rhs, "fro")

    # Print information after linear problem has been solved:
    if displayInfo !== nothing
        displayInfo("linear", u, normRes, pref)
    end

    info = MStruct()
    info.error = normRes
    return u, info
end

"""
    u, info = solvebvpNonlinear(N, rhs, L, u0, res, pref, displayInfo)

Port of the private CHEBOP/SOLVEBVPNONLINEAR: Newton's method (with
error-oriented damping) for a nonlinear BVP.  `L` is the linearization at
`u0` and `res` the residual of N.op at `u0`.
"""
function solvebvpNonlinear(N::ChebOp, rhs, L, u0, res, pref, displayInfo)
    # Extract info from the CHEBOPPREF:
    maxIter = pref.maxIter
    bvpTol = pref.bvpTol
    bvpTolNonlinear = 200 * bvpTol

    # Are we doing damped Newton iteration?
    prefDamping = mtrue(pref.damping)
    damping = prefDamping

    # Assign initial guess to u:
    u = u0

    # Initialise the independent variable:
    x = chebfun(t -> t, N.domain)

    # Counter for number of Newton steps taken.
    newtonCounter = 0

    # Variables for controlling the display:
    success = false
    giveUp = 0.0
    maxIterExceeded = false
    stopReq = false
    terminate = false

    # Store a vector with the norms of the Newton updates:
    normDeltaVec = zeros(maxIter)

    # Initial damping parameter:
    lambda = 1.0

    # Subtract the rhs from the residual:
    res = res - rhs

    # Initial error estimate:
    errEst = Inf

    # Store information about the damping:
    dampingInfo = MStruct()
    dampingInfo.errTol = bvpTolNonlinear
    dampingInfo.normDeltaOld = nothing
    dampingInfo.normDeltaBar = nothing
    dampingInfo.lambda = lambda
    dampingInfo.lambdaMin = pref.lambdaMin
    dampingInfo.newtonCounter = newtonCounter
    dampingInfo.deltaBar = nothing
    dampingInfo.damping = damping
    dampingInfo.x = x
    dampingInfo.giveUp = 0.0

    # Need the diffOrder of the problem for the BC residual:
    diffOrder = L.diffOrder

    delta = nothing
    displayFig = nothing
    displayTimer = nothing
    cFactor = NaN
    normDeltaOld = NaN

    # Start the Newton iteration.
    while !terminate
        # Compute a Newton update:
        delta, disc, converged = linsolve(L, res, pref, vscale(u); nargout = 3)

        # If we were unable to solve for the Newton step, we give up:
        if !converged
            giveUp = 1.0
            break
        end

        # We had two minus signs: the update is -L\res.
        delta = -delta

        # Store the norm of the update.
        normDelta = norm(delta)
        dampingInfo.normDelta = normDelta

        # Check if the initial guess is a solution:
        if newtonCounter == 0
            if normDelta / sum(vscale(u)) < bvpTol
                displayInfo("exactInitial", pref)
                info = MStruct()
                info.error = NaN
                info.normDelta = normDelta
                return u, info
            else
                displayFig, displayTimer = displayInfo("init", u0, pref)
            end
        end

        if damping
            # Find a damped Newton step:
            u, dampingInfo = dampingErrorBased(N, u, rhs, delta, L, disc, dampingInfo, pref)

            # Error estimate is meaningless in damped phase.
            errEst = NaN

            # Extract info from the dampingInfo structure:
            lambda = dampingInfo.lambda
            cFactor = dampingInfo.cFactor
            damping = mtrue(dampingInfo.damping)
            giveUp = dampingInfo.giveUp
            success = mtrue(dampingInfo.success)
        else # We are in undamped phase
            # Update lambda:
            if newtonCounter == 0
                cFactor = NaN
            else
                cFactor = normDelta / normDeltaOld
                if cFactor >= 1
                    # Iteration stopped contracting: switch back to damping.
                    damping = prefDamping
                    if damping
                        continue    # Go back to the start of loop
                    else
                        u = u + delta
                    end
                else
                    # Update the error estimate:
                    errEst = normDelta / (1 - cFactor^2)
                    # Take a full Newton step:
                    lambda = 1.0
                    u = u + delta
                end
            end
        end

        # Increase the Newton counter:
        newtonCounter += 1
        dampingInfo.newtonCounter = newtonCounter

        # Store the norm of the update:
        if newtonCounter <= length(normDeltaVec)
            normDeltaVec[newtonCounter] = normDelta
        else
            push!(normDeltaVec, normDelta)
        end
        normDeltaOld = normDelta
        dampingInfo.normDeltaOld = normDeltaOld

        # Find the maximum length of the current solution:
        len = maximum(_chebop_blocklength(b) for b in u.blocks)

        # Print info to command window, and/or show plot of progress:
        displayTimer, stopReq = displayInfo("iter", u, delta, newtonCounter,
            normDelta, cFactor, _chebop_blocklength(delta.blocks[1]), lambda, len,
            displayFig, displayTimer, pref)

        if errEst < bvpTolNonlinear
            success = true
        elseif newtonCounter > maxIter
            maxIterExceeded = true
        elseif stopReq
            # User requested to stop the iteration.
        else
            # Linearize around current solution:
            L, res = linearize(N, u, x; nargout = 2)
            # Need to subtract the RHS from the residual:
            res = res - rhs
        end

        # Should we stop the Newton iteration?
        if success || maxIterExceeded || giveUp == 1 || stopReq
            break
        end
    end

    # Evaluate how well the solution satisfies the boundary conditions:
    errEstBC = _chebop_normBCres(N, u, x, diffOrder, pref)

    # Print information depending on why we stopped the Newton iteration.
    if success
        displayInfo("final", u, delta, newtonCounter, errEst, errEstBC,
                    displayFig, displayTimer, pref)
    elseif maxIterExceeded
        cheb_warn("CHEBFUN:CHEBOP:solvebvpNonlinear:maxIter",
                  "Newton iteration failed. Maximum number of iterations exceeded.\n" *
                  "See help cheboppref for how to increase the number of steps allowed.")
    elseif giveUp != 0
        cheb_warn("CHEBFUN:CHEBOP:solvebvpNonlinear:notConvergent",
                  "Newton iteration failed.\n" *
                  "Please try supplying a better initial guess via the .init field \n" *
                  "of the chebop.")
    end

    # Return useful information in the INFO structure
    info = MStruct()
    info.normDelta = normDeltaVec[1:newtonCounter]
    info.error = errEst
    info.converged = success
    return u, info
end

_chebop_blocklength(b::Union{ChebFun,Quasimatrix}) = length(b)
_chebop_blocklength(b::Number) = 1
_chebop_blocklength(b) = length(b)

# Compute the norm of the residual of the boundary conditions.
function _chebop_normBCres(N::ChebOp, u, x, diffOrder, pref)
    # Start by computing the norm of the residual of the BCs:
    bcNorm = 0.0

    # Are we working with the @(x,u) [diff(u{1}) + u{2}; ...] syntax?
    cellArg = nargin(N) <= 2 && maximum(size(u)) > 1

    uBlocks = vec(u.blocks)

    if !_isemptyval(N.lbc)
        lbcU = cellArg ? getfield(N, :lbc)(u) : N.lbc(uBlocks...)
        bcNorm += _chebop_bcnormsq(lbcU, N.domain[1])
    end

    if !_isemptyval(N.rbc)
        rbcU = cellArg ? getfield(N, :rbc)(u) : N.rbc(uBlocks...)
        bcNorm += _chebop_bcnormsq(rbcU, N.domain[end])
    end

    # Check whether the discretization uses periodic functions:
    tech = returnTech(pref.discretization)
    isPeriodic = isPeriodicTech(tech())

    if !_isemptyval(N.bc) || pref.discretization === trigcolloc
        if _chebop_isperiodici(N.bc) || isPeriodic
            # Compute the norm of the periodic conditions:
            bcU = 0.0
            for k in 1:length(uBlocks)
                for l in 0:maximum(diffOrder[:, k])
                    dl = diff(uBlocks[k], l)
                    bcU += (feval(dl, N.domain[end]) - feval(dl, N.domain[1]))^2
                end
            end
            bcNorm += bcU
        else
            bcU = cellArg ? getfield(N, :bc)(x, u) : N.bc(x, uBlocks...)
            bcNorm += _chebop_norm2(bcU)^2
        end
    end

    return sqrt(bcNorm)
end

function _chebop_bcnormsq(bcU, pt)
    if bcU isa Union{ChebFun,Quasimatrix}
        return sum(abs2, feval(bcU, pt))
    elseif bcU isa AbstractChebMatrix
        s = 0.0
        for k in 1:maximum(size(bcU))
            s += _chebop_fevalnum(bcU.blocks[k], pt)^2
        end
        return s
    end
    return 0.0
end
_chebop_fevalnum(v::Number, pt) = v
_chebop_fevalnum(v, pt) = feval(v, pt)

_chebop_norm2(v::Number) = abs(v)
_chebop_norm2(v::AbstractArray{<:Number}) = mnorm(v, 2)
_chebop_norm2(v::AbstractChebMatrix) = norm(v, 2)
_chebop_norm2(v) = norm(v, 2)

"""
    u, dampingInfo = dampingErrorBased(N, u, rhs, delta, L, disc, dampingInfo, pref)

Port of the private CHEBOP/DAMPINGERRORBASED: find a damped Newton step
(error-oriented damping of Deuflhard, "Newton Methods for Nonlinear
Problems", 2004).
"""
function dampingErrorBased(N::ChebOp, u, rhs, delta, L, disc, dampingInfo, pref)
    # Extract info from the dampingInfo struct
    errTol = dampingInfo.errTol
    lambda = dampingInfo.lambda
    lambdaMin = dampingInfo.lambdaMin
    newtonCounter = dampingInfo.newtonCounter
    normDelta = dampingInfo.normDelta
    normDeltaBar = dampingInfo.normDeltaBar
    normDeltaOld = dampingInfo.normDeltaOld
    deltaBar = dampingInfo.deltaBar
    x = dampingInfo.x
    giveUp = dampingInfo.giveUp

    # Number of inputs to the operator:
    numberOfInputs = nargin(N)

    # Have we found an acceptable damping step?
    accept = false
    # Do we want to predict a new value for lambda?
    initPrediction = true
    # Did we find the solution?
    success = false

    dampingInfo = copy(dampingInfo)
    uTrial = u
    cFactor = NaN

    while !accept
        # Compute a prediction for lambda, unless in the first step:
        if newtonCounter > 0 && initPrediction
            mu = (normDeltaOld * normDeltaBar) /
                 (norm(deltaBar - delta, "fro") * normDelta) * lambda
            lambda = min(1, mu)
            initPrediction = false
        end

        # Check whether we have reached the minimum damping parameter:
        if lambda < lambdaMin
            # Take a full Newton step and hope for the best.
            uTrial = u + delta
            accept = true
            normDeltaOld = normDelta
            initPrediction = true
            lambda = 1.0
            giveUp = giveUp + 1 / 2
            cFactor = NaN
            continue
        end

        # Take a trial step:
        uTrial = u + lambda * delta

        # Evaluate the operator at the trial solution:
        if numberOfInputs < 2
            NopTrial = feval(N, uTrial)
        else
            NopTrial = feval(N, x, uTrial)
        end

        # Convert an array-valued CHEBFUN to a CHEBMATRIX:
        if NopTrial isa Union{ChebFun,Quasimatrix} && numColumns(NopTrial) > 1
            NopTrial = chebmatrix(reshape(collect(Any, vec(cheb2cell(NopTrial))), :, 1))
        end

        # The residual of the trial step:
        deResFunTrial = NopTrial - rhs

        # Compute a simplified Newton step:
        deltaBar, disc, converged = linsolve(L, deResFunTrial, disc, vscale(u), pref;
                                             nargout = 3)

        # If we could not solve, we give up:
        if !converged
            giveUp = 1.0
            break
        end

        deltaBar = -deltaBar
        normDeltaBar = norm(deltaBar)

        # Contraction factor:
        cFactor = normDeltaBar / normDelta

        # Correction factor for the step size:
        muPrime = (0.5 * normDelta * lambda^2) / norm(deltaBar - (1 - lambda) * delta, "fro")

        # If no contraction, decrease lambda:
        if cFactor >= 1
            lambda = min(muPrime, 0.5 * lambda)
            continue
        end

        # New potential candidate for lambda:
        lambdaPrime = min(1, muPrime)

        # Have we found the solution?
        if lambdaPrime == 1 && normDeltaBar < errTol
            u = uTrial + deltaBar
            success = true
            giveUp = 0.0
            break
        end

        # Switch to the undamped phase?
        if lambdaPrime == 1 && cFactor < 0.5
            dampingInfo.damping = false
        else
            dampingInfo.damping = true
        end

        # Increase lambda if it is too small:
        if lambdaPrime >= 4 * lambda
            lambda = lambdaPrime
            continue
        end

        # Accept the step:
        accept = true
        giveUp = 0.0
    end

    # Return the trial step (as in MATLAB, also when the solution was found):
    u = uTrial

    # Update the dampingInfo structure:
    dampingInfo.lambda = lambda
    dampingInfo.cFactor = cFactor
    dampingInfo.normDeltaBar = normDeltaBar
    dampingInfo.deltaBar = deltaBar
    dampingInfo.giveUp = giveUp
    dampingInfo.success = success
    return u, dampingInfo
end
