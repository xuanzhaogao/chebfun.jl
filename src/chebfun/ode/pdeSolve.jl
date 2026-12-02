# Port of @chebfun/pde15s.m, pde23t.m, pdeSolve.m and the top-level pdeset.m.
#
# Plotting of the solution during the time stepping (MATLAB's default when
# no output is requested, or opts.Plot = 'on') and the CHEBGUI hooks are not
# ported (plotting component / GUI).

"""
    opts = pdeset(name, value, ...)
    opts = pdeset(oldopts, name, value, ...)
    opts = pdeset()

Port of PDESET: options for PDE15S / PDE23T.  The ODESET properties plus
`Eps` (tolerance, default 1e-6), `N` (fixed number of points, default
adaptive), `Plot`, `HoldPlot`, `YLim`, `PlotStyle` (plotting; not used in
Julia), `PDEflag` (vector of Bools: which equations are PDEs (true) or
algebraic/ODE constraints (false)), `AdjustBCs` (adjust inconsistent BCs,
default true) and `ODESolver` (`ode15s` or `ode23t`).  Unset properties are
`nothing`.
"""
function pdeset(varargin...)
    shortNames = ["Eps", "N", "Plot", "HoldPlot", "YLim", "PlotStyle", "PDEflag",
                  "AdjustBCs", "ODESolver"]
    m = length(shortNames)
    pdeOpts = Any[]

    if isempty(varargin)
        opts = odeset()
        for j in 1:m
            setproperty!(opts, Symbol(shortNames[j]), nothing)
        end
        return opts
    end

    args = collect(Any, varargin)
    opts = nothing
    if args[1] isa MStruct
        opts = args[1]
        deleteat!(args, 1)
    end

    # Copy the PDE options of OPTS:
    if opts !== nothing
        for k in 1:m
            namek = shortNames[k]
            if isfield(opts, namek)
                append!(pdeOpts, Any[namek, getproperty(opts, Symbol(namek))])
            end
        end
    end

    # Extract the PDE options from the name-value pairs:
    odeNames = lowercase.(_ODESET_NAMES)
    k = 1
    while k < length(args)
        if !(lowercase(String(args[k])) in odeNames)
            if lowercase(String(args[k])) in ("plot", "holdplot")
                args[k+1] = _pdeset_onoff(args[k+1])
            end
            append!(pdeOpts, args[k:k+1])
            deleteat!(args, k:k+1)
        else
            k += 2
        end
    end

    # Set the ODE options:
    opts = opts === nothing ? odeset(args...) : odeset(opts, args...)
    for j in 1:m
        setproperty!(opts, Symbol(shortNames[j]), nothing)
    end

    # Set the PDE options:
    for k in 1:2:length(pdeOpts)
        name = lowercase(String(pdeOpts[k]))
        j = findfirst(s -> lowercase(s) == name, shortNames)
        if j === nothing
            cheb_error("CHEBFUN:pdeset:unknownOption",
                       "Unrecognized property name $(pdeOpts[k]).")
        end
        setproperty!(opts, Symbol(shortNames[j]), pdeOpts[k+1])
    end
    return opts
end

_pdeset_onoff(in::AbstractString) = in
_pdeset_onoff(in::Symbol) = String(in)
_pdeset_onoff(in) = mtrue(in) ? "on" : "off"

"""
    uu = pde15s(pdefun, t, u0, bc[, opts][, n])
    t, uu = pde15s(...; nargout = 2)
    t, u, v, ... = pde15s(...; nargout = 1 + number of variables)

Port of CHEBFUN/PDE15S: solve the time-dependent PDE (system)
`u_t = pdefun(t, x, u)` with the CHEBFUN initial condition `u0` (array-valued
for systems) and boundary conditions `bc` by the method of lines
(Chebyshev collocation in space, ODE15S in time).  `pdefun` is a function
`(t, x, u) -> ...` (or `u -> ...`, `(u, v) -> ...` for systems, ...) using
`diff(u, k)`, `sum(u)`, `cumsum(u)`, `fred(K, u)` of CHEBDOUBLE objects.
`bc` is "dirichlet", "neumann", "periodic", a struct with fields `left`,
`right` (keywords, values, or functions `(t, x, u) -> ...`), `middle`.
`t` are the output times (with two entries, 51 equispaced times are used).
`opts` is a PDESET structure; `n` a fixed number of points.  The result is a
quasimatrix (one column per output time) or a CHEBMATRIX for systems.
"""
function pde15s(varargin...; nargout::Int = 1)
    args = collect(Any, varargin)
    optsPassed = false
    for k in 1:length(args)
        if args[k] isa MStruct && isfield(args[k], :ODESolver)
            args[k] = copy(args[k])
            args[k].ODESolver = ode15s
            optsPassed = true       # We know now that options were passed.
            break                   # No need to continue the loop.
        end
    end
    if !optsPassed
        push!(args, pdeset("ODESolver", ode15s))
    end
    return pdeSolve(args...; nargout = nargout)
end

"""
    uu = pde23t(pdefun, t, u0, bc[, opts][, n])

Port of CHEBFUN/PDE23T: as PDE15S, with the ODE23T time stepper.
"""
function pde23t(varargin...; nargout::Int = 1)
    args = collect(Any, varargin)
    optsPassed = false
    for k in 1:length(args)
        if args[k] isa MStruct && isfield(args[k], :ODESolver)
            args[k] = copy(args[k])
            args[k].ODESolver = ode23t
            optsPassed = true
            break
        end
    end
    if !optsPassed
        push!(args, pdeset("ODESolver", ode23t))
    end
    return pdeSolve(args...; nargout = nargout)
end

"""
    pdeSolve(pdeFun, tIn, u0, bc[, opt][, N]; nargout = 1)

Port of the hidden CHEBFUN/PDESOLVE: the solver behind PDE15S and PDE23T.
"""
function pdeSolve(pdeFun, tIn, u0, bc, varargin...; nargout::Int = 1)
    # Default options:
    tol = 1e-6             # 'eps' in Chebfun terminology
    adjustBCs = true       # Adjust inconsistent BCs
    throwBCwarning = true  # Throw a warning for inconsistent BCs
    timeChunks = 51        # Default number of time slices if not specified

    # Parse the variable inputs:
    if length(varargin) == 2
        opt = copy(varargin[1])
        opt.N = varargin[2]
    elseif length(varargin) == 1
        if varargin[1] isa MStruct
            opt = copy(varargin[1])
        else
            opt = pdeset()
            opt.N = varargin[1]
        end
    else
        opt = pdeset()
    end
    optN = getfield_default(opt, :N, NaN)
    optN = optN isa Number ? Float64(optN) : NaN

    # Get the domain:
    DOMAIN = Float64.(vec(collect(domain(u0, "ends"))))

    # Determine which options were given:
    if isfield(opt, :AdjustBCs) && !_isemptyval(opt.AdjustBCs) && !mtrue(opt.AdjustBCs)
        throwBCwarning = false
        adjustBCs = false
    end
    if !_isemptyval(getfield_default(opt, :Eps, nothing))
        tol = opt.Eps
    end
    ODESOLVER = getfield_default(opt, :ODESolver, ode15s)

    # Determine the time chunks:
    tInv = Float64.(vec(collect(tIn)))
    if length(tInv) == 2
        tt = linspace(tInv[1], tInv[2], timeChunks)
    else
        tt = tInv
    end

    # Initialise variables global to the nested functions:
    ISPERIODIC = false
    DONE = false
    COUNTER = 1

    # Determine the size of the system, i.e., number of dependent variables:
    SYSSIZE = numColumns(u0)
    pdeFun, varNamesParsed = _pdeSolve_parseFun(pdeFun, SYSSIZE)
    if isfield(opt, :difforder)
        DIFFORDER = Int.(vec(collect(opt.difforder)))
    else
        DIFFORDER = _pdeSolve_getDIFFORDER(pdeFun, DOMAIN, SYSSIZE)
    end

    # Recommend PDE23T for non-diffusive problems:
    if maximum(DIFFORDER) < 2 && ODESOLVER === ode15s
        cheb_warn("CHEBFUN:PdeSolver", "PDE23T() is recommended for non-diffusive problems.")
    end

    ##################### Parse the boundary conditions ########################
    if (bc isa AbstractString || bc isa Symbol) &&
            lowercase(String(bc)) in ("neumann", "dirichlet")
        bc = MStruct(:left => String(bc), :right => String(bc))
    elseif (bc isa AbstractVector || bc isa Tuple) && length(bc) == 2
        bc = MStruct(:left => bc[1], :right => bc[2])
    elseif bc isa MStruct
        bc = copy(bc)
    end

    if bc isa MStruct && !isfield(bc, :middle)
        bc.middle = MStruct(:op => nothing)
    end

    numLinBCs = 0 # linear BCS (total)
    numLBCs = 0   # nonlinear LBCs
    numMBCs = 0   # nonlinear other constraints
    numRBCs = 0   # nonlinear RBCs
    BCRHS = Any[] # RHS values for BCs
    opLBC = nothing
    opMBC = nothing
    opRBC = nothing
    leftOps = Any[]
    rightOps = Any[]

    if (bc isa AbstractString || bc isa Symbol) && lowercase(String(bc)) in ("periodic", "trig")
        ISPERIODIC = true
    else
        if !(bc isa MStruct)
            # A function handle (or something else) for "other" constraints:
            bc = MStruct(:left => nothing, :right => nothing, :middle => bc)
        elseif isfield(bc, :left) && !isfield(bc, :right)
            bc.right = nothing
        elseif isfield(bc, :right) && !isfield(bc, :left)
            bc.left = nothing
        elseif !isfield(bc, :left) && !isfield(bc, :right)
            bc = MStruct(:left => nothing, :right => nothing, :middle => bc)
        end

        # Deal with struct input for bc.left and bc.right (deprecated):
        bc.left = _pdeSolve_dealWithStructInput(bc.left)
        bc.right = _pdeSolve_dealWithStructInput(bc.right)

        uTmp = chebdouble(ones(1, SYSSIZE), DOMAIN)

        # Left BCs:
        if _isemptyval(bc.left)
            # No left BCs
        elseif _pdeSolve_isKeyword(bc.left)
            if bc.left isa AbstractVector || bc.left isa Tuple
                v = bc.left[2]
                bcl = bc.left[1]
            else
                v = 0
                bcl = bc.left
            end
            if !isnumeric_op(v)
                cheb_error("CHEBFUN:CHEBFUN:pde15s:nonNumericVal1",
                           "For BCs of the form {char, val} val must be numeric.")
            end
            vv = vec(collect(v))
            BCRHS = Any[x for x in repeat(vv, SYSSIZE)]
            numLinBCs = length(vv) * SYSSIZE
            if lowercase(String(bcl)) == "dirichlet"
                A = n -> [1.0 zeros(1, n - 1)]
            elseif lowercase(String(bcl)) == "neumann"
                A = n -> _pdeSolve_neumannLeft(n) * (diff(DOMAIN)[1] / 2)
            else
                cheb_error("CHEBFUN:CHEBFUN:pde15s:bcSyntax1", "Unknown BC syntax")
            end
            for k in 1:SYSSIZE
                push!(leftOps, n -> [zeros(1, (k - 1) * n) A(n) zeros(1, (SYSSIZE - k) * n)])
            end
        elseif bc.left isa Function
            opLBC = first(_pdeSolve_parseFun(bc.left, SYSSIZE, "lbc"))
            numLBCs = maximum(_pdeSolve_size(opLBC(0, DOMAIN[1], uTmp)))
        else
            cheb_error("CHEBFUN:CHEBFUN:pde15s:bcSyntax2", "Unknown BC syntax")
        end

        # Other BCs:
        if isfield(bc, :middle) && bc.middle isa Function
            opMBC = first(_pdeSolve_parseFun(bc.middle, SYSSIZE, "bc"))
            numMBCs = maximum(_pdeSolve_size(opMBC(0, mmean(DOMAIN), uTmp)))
        end

        # Right BCs:
        if _isemptyval(bc.right)
            # No right BCs
        elseif _pdeSolve_isKeyword(bc.right)
            if bc.right isa AbstractVector || bc.right isa Tuple
                v = bc.right[2]
                bcr = bc.right[1]
            else
                v = 0
                bcr = bc.right
            end
            if !isnumeric_op(v)
                cheb_error("CHEBFUN:CHEBFUN:pde15s:nonNumericVal1",
                           "For BCs of the form {char, val} val must be numeric.")
            end
            vv = vec(collect(v))
            append!(BCRHS, Any[x for x in repeat(vv, SYSSIZE)])
            numLinBCs += length(vv) * SYSSIZE
            if lowercase(String(bcr)) == "dirichlet"
                Ar = n -> [zeros(1, n - 1) 1.0]
            elseif lowercase(String(bcr)) == "neumann"
                Ar = n -> _pdeSolve_neumannRight(n) * (diff(DOMAIN)[1] / 2)
            else
                cheb_error("CHEBFUN:CHEBFUN:pde15s:bcSyntax3", "Unknown BC syntax")
            end
            for k in 1:SYSSIZE
                push!(rightOps, n -> [zeros(1, (k - 1) * n) Ar(n) zeros(1, (SYSSIZE - k) * n)])
            end
        elseif bc.right isa Function
            opRBC = first(_pdeSolve_parseFun(bc.right, SYSSIZE, "rbc"))
            numRBCs = maximum(_pdeSolve_size(opRBC(0, DOMAIN[end], uTmp)))
        else
            cheb_error("CHEBFUN:CHEBFUN:pde15s:bcSyntax4", "Unknown BC syntax")
        end
    end

    # Sum up all the BCs:
    numBCs = numLinBCs + numLBCs + numMBCs + numRBCs

    ######################## Mass matrix / PDE flags ###########################
    if isfield(opt, :PDEflag) && !_isemptyval(opt.PDEflag)
        pdeFlag = vec(collect(opt.PDEflag))
    else
        pdeFlag = [true]
    end
    if length(pdeFlag) == 1
        pdeFlag = fill(pdeFlag[1], SYSSIZE)
    end

    ###################### Choose the discretization ###########################
    if !ISPERIODIC
        techType = ChebTech2
        points = (n, d) -> chebpts(n, d)
        mydouble = chebdouble
    else
        techType = TrigTech
        points = (n, d) -> trigpts(n, d)
        mydouble = trigdouble
        u0 = chebfun(u0, "trig", "eps", tol)
        u0 = simplify(u0, tol)
    end

    # ODE tolerances: (AbsTol and RelTol must be <= Tol/10)
    aTol = odeget(opt, "AbsTol", tol)
    rTol = odeget(opt, "RelTol", tol)
    if isnan(optN)
        aTol = min(aTol, tol)
        rTol = min(rTol, tol)
    end
    opt.AbsTol = aTol
    opt.RelTol = rTol

    # Check for (and try to remove) piecewise initial conditions:
    u0Trans = u0 isa ChebFun ? u0.isTransposed : u0.columns[1].isTransposed
    if u0Trans
        u0 = transpose(u0)
    end
    if u0 isa ChebFun && length(u0.funs) > 1
        u0 = merge(u0, "all")
        if length(u0.funs) > 1
            cheb_error("CHEBFUN:CHEBFUN:pde15s:piecewise",
                       "Piecewise initial conditions are not supported.")
        end
    end

    # Simplify initial condition to have as few points as possible:
    if isnan(optN)
        u0 = simplify(u0)
    else
        u0 = copy(u0)
        f1 = copy(u0.funs[1])
        f1.onefun = prolong(f1.onefun, Int(optN))
        u0.funs = Any[f1]
    end

    ############################ Time stepping #################################
    uCurrent = u0
    tCurrent = tt[1]
    uOut = Any[uCurrent]
    tOut = [tt[1]]

    # Initialise variables for ONESTEP():
    Mmat = nothing
    Pmat = nothing
    n = 0
    Bmat = zeros(0, 0)
    x = Float64[]
    q = zeros(numBCs)
    BCVALOFFSET = zeros(numBCs)

    # Set the preferences:
    pref = techPref(techType)
    pref.chebfuneps = tol
    currentLength = length(u0)
    tSpan = tt

    # The right-hand side of the ODE system of the method of lines:
    function odeFun(t, U)
        Um = reshape(U, n, SYSSIZE)
        myU = mydouble(Um, DOMAIN)
        F = vec(_pdeSolve_double(pdeFun(t, x, myU)))
        if ISPERIODIC
            return F
        end
        # Project the values onto the lower-degree grid:
        F = Pmat * F
        # Get the algebraic right-hand sides (may be time-dependent):
        local indx
        if numLinBCs > 0
            for l in 1:numLinBCs
                if BCRHS[l] isa Function
                    q[l] = BCRHS[l](t)
                else
                    q[l] = BCRHS[l]
                end
            end
            indx = collect(1:numLinBCs)
            F[indx] = Bmat * vec(Um) - q[indx]
        else
            indx = [0]
        end
        # Replace the algebraic parts with the nonlinear BCs:
        if numLBCs > 0
            indx = indx[end] .+ collect(1:numLBCs)
            fTmp = _pdeSolve_double(opLBC(t, x, myU))
            F[indx] = fTmp[1, :]
        end
        if numMBCs > 0
            indx = indx[end] .+ collect(1:numMBCs)
            F[indx] = vec(_pdeSolve_double(opMBC(t, x, myU)))
        end
        if numRBCs > 0
            indx = indx[end] .+ collect(1:numRBCs)
            fTmp = _pdeSolve_double(opRBC(t, x, myU))
            F[indx] = fTmp[end, :]
        end
        # Adjust the BCs:
        indx = 1:numBCs
        F[indx] = F[indx] - BCVALOFFSET
        return F
    end

    # Output function for a fixed number of points:
    function nonAdaptiveEvent(t, U, flag)
        status = false
        if !isempty(flag)
            return status
        end
        for kk in 1:length(t)
            if !any(abs.(tSpan .- t[kk]) .< 1e-6)
                continue
            end
            Uk = reshape(U[:, kk], n, SYSSIZE)
            uCurrent = chebfun(Uk, DOMAIN, "tech", techType)
            tCurrent = t[kk]
            COUNTER += 1
            _pdeSolve_store!(uOut, tOut, COUNTER, uCurrent, tCurrent)
        end
        return status
    end

    # Output function for adaptive time stepping (check happiness of the
    # solution, and stop to refine the grid if unhappy):
    function adaptiveEvent(t, U, flag)
        status = false
        if !isempty(flag)
            return status
        end
        for kk in 1:length(t)
            Uk = reshape(U[:, kk], currentLength, SYSSIZE)
            c = 1 .+ sin.(collect(1:SYSSIZE))   # Arbitrary linear combination.
            Uk2 = Uk * c / msum(c)
            uk2 = make(techType, Uk2, nothing, pref)
            ishappy, cutoff = happinessCheck(uk2, Uk2, nothing, nothing, pref)
            if ishappy
                # Store data at the requested times:
                if !any(abs.(tSpan .- t[kk]) .< 1e-6)
                    continue
                end
                tCurrent = t[kk]
                uCurrent = chebfun(Uk, DOMAIN, "tech", techType)
                uCurrent = simplify(uCurrent)
                COUNTER += 1
                _pdeSolve_store!(uOut, tOut, COUNTER, uCurrent, tCurrent)
            else
                # Increase the length and stop the integration:
                currentLength = 2 * currentLength - 1
                status = true
                break
            end
        end
        return status
    end

    opt.OutputFcn = isnan(optN) ? adaptiveEvent : nonAdaptiveEvent

    # Solve the PDE on the time steps tSpan:
    function solvePDE(tSpan_)
        # Evaluate the chebfun at the discretization points:
        x = points(currentLength, DOMAIN)
        U0 = feval(uCurrent, x)

        # Make the projection matrices if the size has changed:
        if ISPERIODIC
            n = currentLength
        elseif n == 0 || n != currentLength
            n = currentLength

            # Linear constraints:
            if numLinBCs > 0
                bcop = Any[leftOps; rightOps]
                Bmat = reduce(vcat, Any[f(n) for f in bcop])
            end

            # Projection matrices:
            Z = zeros(numBCs, SYSSIZE * n)
            q = zeros(numBCs)
            Pk = Any[]
            Mk = Any[]
            for kk in 1:SYSSIZE
                xk = chebpts(n - DIFFORDER[kk] + 2, DOMAIN, 2)
                xk = xk[2:end-1]
                push!(Pk, barymat(xk, x))
                push!(Mk, pdeFlag[kk] * Pk[end])
            end
            Pmat = [Z; _pdeSolve_blkdiag(Pk...)]
            Mmat = [Z; _pdeSolve_blkdiag(Mk...)]

            # Set the mass matrix for the ODE solver:
            opt = odeset(opt, "Mass", Mmat, "MassSingular", "yes", "MStateDependence", "none")
        end

        if !ISPERIODIC
            # Check the BCs of the initial condition:
            BCVALOFFSET = zeros(numBCs)  # recover nominal value in next call
            F = odeFun(tSpan_[1], vec(U0))  # also assigns values to "q"
            BCrows = 1:numBCs
            if throwBCwarning && COUNTER > 1 && norm(F[BCrows]) > 0.05 * norm(F)
                cheb_warn("CHEBFUN:CHEBFUN:pde15s:BadIC",
                          "Initial state may not satisfy the boundary conditions.")
                throwBCwarning = false
            end
            if adjustBCs
                BCVALOFFSET = F[BCrows] - q
            end
        end

        # Solve the ODE (the output function stores the solution):
        try
            ODESOLVER(odeFun, tSpan_, vec(U0), opt; nargout = 2)
        catch ME
            if ME isa ChebfunError && ME.identifier == "MATLAB:odearguments:SizeIC"
                cheb_error("CHEBFUN:CHEBFUN:pde15s:dims",
                           "Dimension mismatch. Check boundary conditions.")
            else
                rethrow()
            end
        end
        return nothing
    end

    if !isnan(optN)
        currentLength = Int(optN)
        tSpan = tt
        solvePDE(tSpan) # Do all chunks at once!
    else
        currentLength = max(currentLength, 9)
        tCurrent = tt[1]
        tSpan = tt
        # Repeat until we are happy:
        while tCurrent < tt[end] && !DONE
            tSpan = tSpan[.!(tSpan .< tCurrent)]
            solvePDE(tSpan)
        end
    end

    ############################## Outputs #####################################
    nOut = COUNTER
    uOutL = uOut[1:nOut]
    tOut = tOut[1:nOut]
    uOutF = _pdeSolve_prepare4output(uOutL, SYSSIZE)

    if nargout <= 1
        if length(tInv) == 2     # Only T_start and T_end were given.
            uOutF = _pdeSolve_firstLast(uOutF, SYSSIZE)
        end
        return uOutF
    elseif nargout == 2
        return tOut, uOutF
    elseif nargout == 1 + SYSSIZE
        outs = Any[tOut]
        for varCounter in 1:SYSSIZE
            push!(outs, chebfun(chebmatrix(reshape(uOutF.blocks[varCounter, :], 1, :))))
        end
        return Tuple(outs)
    else
        cheb_error("CHEBFUN:CHEBFUN:pdeSolve:nargout", "Incorrect number of output arguments.")
    end
end

# MATLAB uOut{COUNTER} = u; tOut(COUNTER) = t (growing the arrays).
function _pdeSolve_store!(uOut, tOut, k, u, t)
    if k > length(uOut)
        resize!(uOut, k)
        append!(tOut, zeros(k - length(tOut)))
    end
    uOut[k] = u
    tOut[k] = t
    return nothing
end

# MATLAB uOut(:, [1, end]).
function _pdeSolve_firstLast(uOut, SYSSIZE)
    if SYSSIZE == 1
        nc = numColumns(uOut)
        return extractColumns(uOut, [1, nc])
    else
        b = uOut.blocks
        return chebmatrix(b[:, [1, size(b, 2)]])
    end
end

function _pdeSolve_prepare4output(uIn, SYSSIZE)
    if SYSSIZE == 1
        return horzcat(uIn...)
    else
        blocks = Matrix{Any}(undef, SYSSIZE, length(uIn))
        for kk in 1:SYSSIZE
            for j in 1:length(uIn)
                blocks[kk, j] = extractColumns(uIn[j], kk)
            end
        end
        return chebmatrix(blocks) # CHEBMATRIX
    end
end

_pdeSolve_double(v::Number) = fill(Float64(v), 1, 1)
_pdeSolve_double(v::AbstractArray) = v
_pdeSolve_double(v) = double(v)

_pdeSolve_size(v::Number) = (1, 1)
_pdeSolve_size(v::AbstractArray) = size(v)
_pdeSolve_size(v) = size(_pdeSolve_double(v))

_pdeSolve_isKeyword(b) = b isa AbstractString || b isa Symbol ||
    ((b isa AbstractVector || b isa Tuple) && !isempty(b) &&
     (b[1] isa AbstractString || b[1] isa Symbol))

function _pdeSolve_neumannLeft(n)
    x = -cos.(pi * collect(1:n-2) / (n - 1))
    D = [0; 2 ./ (1 .+ x); 0.5]
    D[1:2:end] = -D[1:2:end]
    D[1] = -sum(D)
    return permutedims(D)
end

function _pdeSolve_neumannRight(n)
    x = -cos.(pi * collect(1:n-2) / (n - 1))
    D = [-0.5; 2 ./ (x .- 1); 0]
    D[end:-2:1] = -D[end:-2:1]
    D[end] = -sum(D)
    return permutedims(D)
end

function _pdeSolve_blkdiag(mats...)
    m = sum(size(A, 1) for A in mats)
    nn = sum(size(A, 2) for A in mats)
    out = zeros(m, nn)
    i = 0
    j = 0
    for A in mats
        out[i+1:i+size(A, 1), j+1:j+size(A, 2)] = A
        i += size(A, 1)
        j += size(A, 2)
    end
    return out
end

# Parse the function inputs: convert to the form (t, x, u) -> ... where u is
# a CHEBDOUBLE with one column per variable.
function _pdeSolve_parseFun(inFun, SYSSIZE, bcFlag = nothing)
    # Ensure backwards compatibility:
    inFun, varNamesParsed = _pdeSolve_backCompat(inFun, SYSSIZE)

    # Determine the number of independent variables:
    Nind = _chebop_nargin(inFun) - SYSSIZE
    if Nind == 0
        outFun = (t, x, u) -> _pdeSolve_conv2cell(inFun, u, SYSSIZE)
    elseif Nind == 1
        if bcFlag !== nothing
            if bcFlag == "bc"
                cheb_warn("CHEBFUN:CHEBFUN:pde15s:bcInput",
                          "Please input both time and space independent variable to " *
                          ".BC function handle inputs.\nAssuming given variable is " *
                          "time.")
                outFun = (t, x, u) -> _pdeSolve_conv2cell(inFun, u, SYSSIZE, x)
            else
                outFun = (t, x, u) -> _pdeSolve_conv2cell(inFun, u, SYSSIZE, t)
            end
        else
            outFun = (t, x, u) -> _pdeSolve_conv2cell(inFun, u, SYSSIZE, x)
        end
    elseif Nind == 2
        outFun = (t, x, u) -> _pdeSolve_conv2cell(inFun, u, SYSSIZE, t, x)
    else
        cheb_error("CHEBFUN:CHEBFUN:pde15s:inputs_ind",
                   "Incorrect number of independent variables in input function. " *
                   "(Must be 0, 1, or 2).")
    end
    return outFun, varNamesParsed
end

# Convert column CHEBDOUBLE inputs to the arguments of the user function.
function _pdeSolve_conv2cell(oldFun, u, SYSSIZE, varargin...)
    tmpCell = Any[extractColumns(u, qk) for qk in 1:SYSSIZE]
    return oldFun(varargin..., tmpCell...)
end

# Determine the differential order of the PDE (using CHEBDOUBLE objects).
function _pdeSolve_getDIFFORDER(pdeFun, DOMAIN, SYSSIZE)
    tmp = chebdouble(zeros(SYSSIZE, SYSSIZE), DOMAIN)
    v = pdeFun(0, 0, tmp)
    d = v isa ChebDouble ? v.diffOrder : get(v, "diffOrder")
    return max.(Int.(vec(collect(d))), 0)
end

function _pdeSolve_dealWithStructInput(in)
    if in isa MStruct
        cheb_warn("CHEBFUN:CHEBFUN:pde15s:bcstruct",
                  "PDE15S no longer supports struct inputs for bc.left and bc.right.")
        if isfield(in, :val)
            return Any[in.op, in.val]
        else
            return in.op
        end
    elseif _isemptyval(in)
        return nothing
    elseif isnumeric_op(in)
        return Any["dirichlet", in]
    else
        return in
    end
end

# Support for the old syntax @(u, t, x, diff) (diff, sum, cumsum, fred as
# arguments).  MATLAB parses the string of the function handle; here the
# argument names of the Julia function are used.
function _pdeSolve_backCompat(inFun, SYSSIZE)
    names = try
        ms = collect(methods(inFun))
        length(ms) == 1 ? String.(Base.method_argnames(ms[1])[2:end]) : String[]
    catch
        String[]
    end
    idx = findfirst(v -> v in ("diff", "Diff", "D"), names)
    if idx === nothing
        return inFun, names
    end
    cheb_warn("CHEBFUN:CHEBFUN:pde15s:oldSyntax",
              "The syntax with diff as an input argument is deprecated and may not be " *
              "supported in future releases.\n Please see the PDE15S documentation for details.")
    nIn = _chebop_nargin(inFun)
    # New order of the variables: independent variables first, then the
    # dependent variables (MATLAB: varNames([(1+SYSSIZE):(idx-1), 1:SYSSIZE])).
    newOrder = [collect((1+SYSSIZE):(idx-1)); collect(1:SYSSIZE)]
    funList = Any[diff, sum, cumsum, fred]
    extra = Any[funList[k+1] for k in 0:(nIn-idx)]
    nNew = idx - 1
    g = (args...) -> begin
        old = Vector{Any}(undef, idx - 1)
        for (j, p) in enumerate(newOrder)
            old[p] = args[j]
        end
        inFun(old..., extra...)
    end
    return _chebop_withnargs(nNew, g), names[newOrder]
end
