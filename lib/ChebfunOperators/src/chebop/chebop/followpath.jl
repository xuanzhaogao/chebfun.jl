# Port of @chebop/deflate.m, followpath.m, newtonBVP.m and tangentBVP.m.

"""
    N = deflate(N, r, p, alp[, type])

Port of CHEBOP/DEFLATE: deflate the known solutions `r` (a CHEBFUN or a
CHEBMATRIX of CHEBFUNs) from the (scalar) nonlinear CHEBOP `N`, so that
Newton's method converges to a different solution: the operator becomes
`N.op(u) * (1/prod ||u - r_k||^p + alp)` with the "L2" (default) or "H1"
norm (`type`).
"""
function deflate(N::ChebOp, r, p, alp, type = "L2")
    # Convert the roots to a CHEBMATRIX:
    if r isa ChebFun
        r = chebmatrix(r)
    end

    # Deflation is only supported for scalar problems:
    if _chebop_nargin(N.op) > 2
        cheb_error("CHEBFUN:CHEBOP:deflate:nargin",
                   "Currently, CHEBOP deflation only supports scalar problems.")
    end

    N = copy(N)
    op = N.op
    if _chebop_nargin(op) == 1
        N.op = (x, u) -> deflationFun(op(u), u, r, p, alp, type)
    else
        N.op = (x, u) -> deflationFun(op(x, u), u, r, p, alp, type)
    end
    return N
end

"""
    uquasi, lamvec, mvec, lamfun, mfun = followpath(N, lam0, options...)

Port of CHEBOP/FOLLOWPATH: pseudo-arclength continuation of the solutions
of the parameter-dependent problem `N.op = (x, u, lambda) -> ...` starting
from `lambda = lam0`.  Options (name-value pairs): "uinit" (initial
solution), "direction" (+1/-1), "measure" (a function of u), "plotting",
"maxstepno" (25), "stepmax" (0.5), "stepmin" (1e-4), "stepinit", "printing",
"stopfun" ((u, lambda) -> Bool), "prefs" (a CHEBOPPREF).  Returns a
quasimatrix of solutions, the vectors of lambda values and measures, and
spline CHEBFUNs of lambda and the measure on [0, 1].  (Plotting during the
run is not supported in the Julia port.)
"""
function followpath(N::ChebOp, lam0, varargin...; nargout::Int = 5)
    # Default values of the options:
    uinit = nothing             # By default, use chebop to compute the initial sol
    measure = nothing           # By default, no measure is computed during run
    plotting = false            # By default, don't plot anything during the run
    printing = false            # By default, don't print anything during the run
    direction = 1               # By default, go in positive direction
    stepmax = 0.5               # Maximum steplength
    stepmin = 1e-4              # Minimum steplength
    stepinit = nothing          # Initial steplength
    maxstepno = 25              # Maximum number of steps taken
    stopfun = (u, lambda) -> false   # Default stopfun that always evaluates to false
    prefs = nothing

    # Parse the name-value pairs:
    args = collect(Any, varargin)
    while !isempty(args)
        if !(args[1] isa AbstractString || args[1] isa Symbol) && !isnumeric_op(args[2])
            cheb_error("followpath:inputArgument", "Incorrect options input arguments")
        end
        val = args[2]
        name = lowercase(String(args[1]))
        if name == "uinit"
            uinit = val
        elseif name == "direction"
            direction = val
        elseif name == "measure"
            measure = val
        elseif name == "plotting"
            plotting = mtrue(val)
        elseif name == "maxstepno"
            maxstepno = Int(val)
        elseif name == "stepmax"
            stepmax = val
        elseif name == "stepmin"
            stepmin = val
        elseif name == "stepinit"
            stepinit = val
        elseif name == "printing"
            printing = mtrue(val)
        elseif name == "stopfun"
            stopfun = val
        elseif name == "prefs"
            prefs = val
        end
        deleteat!(args, 1:2)
    end

    if stepinit === nothing
        stepinit = stepmax
    end

    # Compute the initial solution, if needed:
    if uinit === nothing
        if printing
            println("=====================================================")
            print("Computing initial solution for pathfollowing...")
        end
        Ninit = copy(N)
        op = N.op
        Ninit.op = (x, u) -> op(x, u, lam0)
        if !_isemptyval(Ninit.bc)
            bc0 = Ninit.bc
            Ninit.bc = (x, u) -> bc0(x, u, lam0)
        end
        if !_isemptyval(Ninit.lbc)
            lbc0 = Ninit.lbc
            Ninit.lbc = u -> lbc0(u, lam0)
        end
        if !_isemptyval(Ninit.rbc)
            rbc0 = Ninit.rbc
            Ninit.rbc = u -> rbc0(u, lam0)
        end
        uinit = Ninit \ 0
        if printing
            println(" done!")
            println("=====================================================\n")
        end
    end

    # Determine the discretization:
    if prefs === nothing
        prefs = cheboppref()
        L = linearize(N, [uinit; lam0])
        lengthDom = max(length(L.domain), length(_chebop_domainof(uinit)))
        prefs = determineDiscretization(N, lengthDom, prefs)
    end

    haveMeasure = measure !== nothing

    # Store the solutions, parameter values and measures:
    uquasi = Vector{Any}(undef, maxstepno + 1)
    uquasi[1] = uinit
    lamvec = zeros(maxstepno + 1)
    lamvec[1] = lam0
    mvec = zeros(maxstepno + 1)
    measu = NaN
    if haveMeasure
        measu = measure(uinit)
        mvec[1] = measu
    end

    if plotting && !haveMeasure
        cheb_error("CHEBFUN:CHEBOP:followpath:plotButNoMeasure",
                   "If plotting is ON for path-following, measure has to be supplied.")
    end

    # The domain and the independent variable:
    dom = _chebop_domainof(uinit)
    x = chebfun(t -> t, dom)
    # Scaling for the arclength (MATLAB: diag(sum(dom)), where dom is a
    # double vector, i.e. the scalar sum(dom)):
    dSum = sum(dom)
    told = chebfun(0, dom)
    tauold = 1.0

    if printing
        if haveMeasure
            println("#Sol    #Newton     lambda     Steplength    Measure    ")
            println("--------------------------------------------------------")
            @printf("%3i \t       \t   %6.2e \t            %6.2e \n", 1, lam0, measu)
        else
            println("#Sol    #Newton     lambda     Steplength   ")
            println("--------------------------------------------")
            @printf("%3i \t       \t   %6.2e \t \n", 1, lam0)
        end
    end

    # Main loop:
    retract = false
    counter = 1
    uold = uinit
    lamold = lam0
    sl = stepinit
    t = nothing
    tau = nothing
    laminit = lam0
    while counter < maxstepno
        if !retract
            # Find a tangent direction:
            t, tau = tangentBVP(N, uold, lamold, told, tauold, x, dSum, prefs)
            # Move in the chosen direction in the first step:
            if counter == 1
                t = direction * t
                tau = direction * tau
            end
            # Initial guess for the next point:
            uinit = uold + sl * t
            laminit = lamold + sl * tau
        end

        # Find the next point on the path:
        u, lam, newtonIter, retract = newtonBVP(N, uinit, laminit, t, tau, x, dSum, prefs)

        if retract
            # Newton did not converge: decrease the steplength.
            sl = sl / 4
            uinit = uold + sl * t
            laminit = lamold + sl * tau
            if sl < stepmin
                println("FAILED: sl < stepmin")
                break
            end
            continue
        end

        counter += 1
        if haveMeasure
            measu = measure(u)
            mvec[counter] = measu
        end
        lamvec[counter] = lam

        if printing
            if haveMeasure
                @printf("%3i \t   %2i \t   %6.2e \t %6.4f     %6.2e \n", counter,
                        newtonIter, lam, sl, measu)
            else
                @printf("%3i \t   %2i \t   %6.2e \t %6.4f \n", counter, newtonIter, lam, sl)
            end
        end

        # Increase the steplength if Newton converged quickly:
        if newtonIter <= 3
            sl = min(sl * 2, stepmax)
        end

        # Update the old values:
        told = t
        tauold = tau
        uold = u
        lamold = lam
        uquasi[counter] = u

        # Stop if the user-defined stop function says so:
        if mtrue(stopfun(u, lam))
            break
        end
    end

    # Remove unused entries:
    uquasi = uquasi[1:counter]
    lamvec = lamvec[1:counter]
    mvec = mvec[1:counter]

    # Convert the solutions to a quasimatrix:
    uquasi = chebfun(chebmatrix(reshape(uquasi, 1, :)))
    lamfun = chebfun_spline(linspace(0, 1, length(lamvec)), lamvec)
    mfun = chebfun_spline(linspace(0, 1, length(lamvec)), mvec)
    out = (uquasi, lamvec, mvec, lamfun, mfun)
    return nargout <= 1 ? out[1] : out[1:nargout]
end

"""
    u, lam, iter, retract = newtonBVP(N, u, lam, t, tau, x, dsum, prefs)

Port of the private CHEBOP/NEWTONBVP: Newton's method for the augmented
system of pseudo-arclength continuation.
"""
function newtonBVP(N::ChebOp, u, lam, t, tau, x, dsum, prefs)
    # The linear functional for the arclength condition:
    Jm = [t' * dsum tau]
    normu = norm(u)
    accept = false
    iter = 0
    retract = false
    while !accept
        # Linearize around the current point:
        S, res = linearize(N, [u; lam], x; nargout = 2)
        # Homogeneous boundary conditions for the Newton update:
        Scon = copy(S.constraint)
        Scon.values = 0 .* Scon.values
        L = linop([S; Jm])
        L.constraint = Scon
        rhs = [-res.blocks[1]; 0]
        # Solve for the Newton update:
        dudlam = linsolve(L, rhs, prefs)
        du = dudlam.blocks[1]
        dlam = dudlam.blocks[2]
        u = u + du
        lam = lam + dlam
        iter += 1
        if norm(du, 2) / normu < 1e-3
            accept = true
        elseif iter >= 5
            retract = true
            return u, lam, iter, retract
        end
    end
    return u, lam, iter, retract
end

"""
    t, tau = tangentBVP(N, u, lambda, told, tauold, x, dSum, prefs)

Port of the private CHEBOP/TANGENTBVP: the tangent direction to the solution
curve for pseudo-arclength continuation.
"""
function tangentBVP(N::ChebOp, u, lambda, told, tauold, x, dSum, prefs)
    d = _chebop_domainof(u)
    # Linearize around the current point:
    S = linearize(N, [u; lambda], x)
    Jm = [told' * dSum tauold]
    Scon = copy(S.constraint)
    S = linop([S; Jm])
    Scon.values = 0 .* Scon.values
    S.constraint = Scon
    rhs = [chebfun(0, d); 1]
    # Solve for the tangent:
    ttau = linsolve(S, rhs, prefs)
    t = ttau.blocks[1]
    tau = ttau.blocks[2]
    # Normalize:
    scale = sqrt(t' * t + tau^2)
    t = t / scale
    tau = tau / scale
    return t, tau
end
