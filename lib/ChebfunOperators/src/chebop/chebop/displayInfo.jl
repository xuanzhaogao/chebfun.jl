# Port of @chebop/displayInfo.m, displayInfoInit.m, displayInfoIter.m,
# displayInfoFinal.m, displayInfoLinear.m, displayInfoExactInitial.m and
# displayIVPinfo.m.
#
# Plotting of the Newton iterates (pref.plotting ~= 'off') belongs to the
# plotting component and is not done here.

"""
    chebop_displayInfo(mode, args...)

Port of the static CHEBOP.DISPLAYINFO: utility routine for displaying
iteration progress in the BVP solvers.  `mode` is "exactInitial", "init",
"iter", "final" or "linear".  For "init" returns `(displayFig,
displayTimer)`, for "iter" `(displayTimer, stopReq)`.
"""
function chebop_displayInfo(mode, varargin...)
    mode = String(mode)
    if mode == "exactInitial"
        chebop_displayInfoExactInitial(varargin...)
        return nothing
    elseif mode == "init"
        return chebop_displayInfoInit(varargin...)
    elseif mode == "iter"
        return (chebop_displayInfoIter(varargin...), false)
    elseif mode == "final"
        chebop_displayInfoFinal(varargin...)
        return nothing
    elseif mode == "linear"
        chebop_displayInfoLinear(varargin...)
        return nothing
    end
    return nothing
end

_chebop_display(pref) = lowercase(String(pref.display))

"""Port of CHEBOP.DISPLAYINFOINIT: print the header of the Newton iteration."""
function chebop_displayInfoInit(u0, pref)
    display = _chebop_display(pref)
    if display == "iter"
        print("Iter.   || du ||   Contraction    stepsize   len(du)   len(u)")
        print("\n", repeat("-", 62), "\n")
    end
    displayFig = nothing
    displayTimer = time()
    return displayFig, displayTimer
end

"""Port of CHEBOP.DISPLAYINFOITER: print information about a Newton step."""
function chebop_displayInfoIter(u, delta, iterNo, normDelta, cFactor, lenDelta, lambda,
                                lenu, displayFig, displayTimer, pref)
    display = _chebop_display(pref)
    if display == "iter"
        if lambda == 1
            @printf(" %02d %12.2e %12.2e %11.4f %7i %9i \n", iterNo, normDelta, cFactor,
                    lambda, lenDelta, lenu)
        else
            @printf(" %02d %12.2e %12.2e %12.2e %6i %9i \n", iterNo, normDelta, cFactor,
                    lambda, lenDelta, lenu)
        end
    end
    return displayTimer
end

_chebop_discString(pref) =
    ((pref.discretization isa AbstractString && lowercase(pref.discretization) == "coeffs") ||
     pref.discretization === ultraS || pref.discretization === trigspec) ? "Coefficients" : "Values"

"""Port of CHEBOP.DISPLAYINFOFINAL: print information at the end of Newton."""
function chebop_displayInfoFinal(u, delta, iterNo, errEstDE, errEstBC, displayFig,
                                 displayTimer, pref)
    display = _chebop_display(pref)
    if display == "iter" || display == "final"
        println(repeat("-", 62))
        if iterNo == 1
            println("Newton's method converged in 1 iteration.")
        else
            @printf("Newton's method converged in %i iterations.\n", iterNo)
        end
        @printf("Discretization basis used: %s. \n", _chebop_discString(pref))
        @printf("Final error estimate: %.2e (differential equation) \n%30.2e (boundary conditions). \n\n",
                errEstDE, errEstBC)
    end
    return nothing
end

"""Port of CHEBOP.DISPLAYINFOLINEAR: print information for linear problems."""
function chebop_displayInfoLinear(u, normRes, pref = cheboppref())
    display = _chebop_display(pref)
    if display == "iter" || display == "final"
        println(repeat("-", 62))
        l = u isa AbstractChebMatrix ? maximum(_chebop_blocklength(b) for b in u.blocks) : length(u)
        println("Linear equation detected. Converged in one step.")
        @printf("Discretization basis used: %s. \n", _chebop_discString(pref))
        @printf("Length of solution: %i.\n", l)
        @printf("Norm of residual: %.2e.\n", normRes)
        println(repeat("-", 62))
    end
    return nothing
end

"""Port of CHEBOP.DISPLAYINFOEXACTINITIAL."""
function chebop_displayInfoExactInitial(pref)
    if _chebop_display(pref) == "iter"
        print("\n", repeat("-", 62), "\n")
        println("Initial guess appears to be a solution of the BVP. ")
        println("Initial guess returned as the solution.")
        println(repeat("-", 62))
    end
    return nothing
end

"""
    chebop_displayIVPinfo(u, isIVP)

Port of the static CHEBOP.DISPLAYIVPINFO: print information after solving an
initial (`isIVP = 1`) or final value problem.
"""
function chebop_displayIVPinfo(u, isIVP, varargin...)
    if u isa Union{ChebFun,Quasimatrix}
        len = length(u)
    else
        len = maximum(_chebop_blocklength(b) for b in u.blocks)
    end
    if isIVP == 1
        println("Initial value problem detected.")
    else
        println("Final value problem detected.")
    end
    @printf("Number of pieces of the solution: %i.\n", length(_chebop_domainof(u)) - 1)
    @printf("Total length of solution: %i.\n", len)
    return nothing
end
