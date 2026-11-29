# Port of @chebop/parseBC.m, numVars.m, nargin.m, getBCType.m,
# determineDiscretization.m, clearPeriodicBCs.m and vectorizeOp.m.

"""
    result = parseBC(N, BC, type)

Port of the private CHEBOP/PARSEBC: parse boundary conditions for a CHEBOP.
`type` is "lrbc" (for N.lbc / N.rbc) or "bc" (for N.bc).  Numbers / vectors
are converted to a function giving `u - BC[1]; diff(u) - BC[2]; ...` (scalar
problems) or `u1 - BC[1]; u2 - BC[2]; ...` (first-order systems); the
keywords "dirichlet" and "neumann" to `u -> u` and `u -> diff(u)`.
"""
function parseBC(N::ChebOp, BC, type)
    # Need to know the number of inputs to the operator.
    numIn = nargin(N)
    BC = _chebop_empty2nothing(BC)

    if _isemptyval(BC)
        result = nothing

    elseif isnumeric_op(BC)
        BCv = Float64.(vec(collect(BC)))
        result = (varargin...) -> _chebop_setupNumericalConditions(BCv, varargin)

    elseif BC isa Function
        nBC = _chebop_nargin(BC)
        if (numIn == 0) || ((numIn == 1) && (nBC == 1)) ||
                (type == "lrbc" && nBC == numIn - 1) ||
                (type == "lrbc" && nBC == -1) ||
                (type == "bc" && nBC == numIn) ||
                (type == "bc" && nBC == numIn + 1)
            # If the function is not identical to its vectorized form, we
            # vectorize it (assuming that property is turned on):
            if N.vectorize
                result = chebop_vectorizeOp(BC)
            else
                result = BC
            end
        else
            cheb_error("CHEBFUN:CHEBOP:parseBC:inputs",
                       "Number of inputs to BCs do not match operator.")
        end

    elseif (BC isa AbstractString || BC isa Symbol) && lowercase(String(BC)) == "neumann"
        if numIn <= 2
            result = u -> diff(u)
        else
            cheb_error("CHEBFUN:CHEBOP:parseBC:neuman",
                       "Can only assign scalar BCs to scalar problems.")
        end

    elseif (BC isa AbstractString || BC isa Symbol) && lowercase(String(BC)) == "dirichlet"
        if numIn <= 2
            result = u -> u
        else
            cheb_error("CHEBFUN:CHEBOP:parseBC:dirichlet",
                       "Can only assign scalar BCs to scalar problems.")
        end

    elseif (BC isa AbstractVector || BC isa Tuple) && length(BC) == 2 &&
            (BC[2] isa AbstractString || BC[2] isa Symbol) && isnumeric_op(BC[1])
        cheb_warn("CHEBFUN:CHEBOP:parseBC:keywordbc",
                  "Keyword/value specifications of boundary conditions are " *
                  "deprecated and may be removed in future versions of Chebfun.")
        val = BC[1]
        kw = lowercase(String(BC[2]))
        if kw == "neumann" && numIn <= 2
            result = u -> diff(u) - val
        elseif kw == "dirichlet" && numIn <= 2
            result = u -> u - val
        else
            cheb_error("CHEBFUN:CHEBOP:parseBC:cell",
                       "Unable to parse cell input to set BC.")
        end

    else
        cheb_error("CHEBFUN:CHEBOP:parseBC:unknown", "Unsupported format of BCs.")
    end
    return result
end

# Construct the conditions from a vector of numbers (MATLAB passes the cell
# VARARGIN of the BC function as a single argument).
function _chebop_setupNumericalConditions(BC::Vector{Float64}, varargin)
    u = varargin
    if length(u) == 1
        # Scalar problem: condition on the value of the solution and its
        # derivatives.
        u = u[1]
        out = u - BC[1]
        for bcCounter in 2:length(BC)
            out = [out; diff(u, bcCounter - 1) - BC[bcCounter]]
        end
    else
        # Coupled system: conditions on the value of each solution component.
        if length(u) != length(BC)
            cheb_error("CHEBFUN:CHEBOP:parseBC:numberOfConditions",
                       "The number of initial/final conditions appears to be greater than" *
                       " the number of variables in problem. Specifying boundary " *
                       "conditions as a vector for systems is only supported for first " *
                       "order systems.")
        end
        out = u[1] - BC[1]
        for bcCounter in 2:length(BC)
            out = [out; u[bcCounter] - BC[bcCounter]]
        end
    end
    return out
end

"""
    nargin(N::ChebOp)

Port of CHEBOP/NARGIN: the number of input arguments to N.OP (0 if empty).
"""
nargin(N::ChebOp) = _isemptyval(N.op) ? 0 : _chebop_nargin(N.op)

"""
    nVars = numVars(N)

Port of CHEBOP/NUMVARS: the number of variables N operates on.  For
operators `(x, u) -> ...` using the CHEBMATRIX syntax `u[k]`, the largest
constant index `k` is found in the lowered code of N.OP (MATLAB parses the
string of the function handle), unless N.numVars is set.
"""
function numVars(N::ChebOp)
    narginN = nargin(N)
    if narginN > 2
        # The case @(x,u,v) [diff(u) - v; diff(v) - u]
        nVars = narginN - 1
    elseif !_isemptyval(N.numVars)
        nVars = N.numVars # Lucky us!
    else
        # The variable name is the first argument if the operator has one
        # input, otherwise the second one.
        argpos = narginN == 1 ? 1 : 2
        if narginN < 1
            cheb_warn("CHEBFUN:CHEBOP:numVars:numberOfArguments",
                      "Unable to determine the number of variable that the " *
                      "chebop\noperates on. Assuming problem is a scalar problem," *
                      " results might be\nunreliable. Please specify the number" *
                      " of variables that the operator\n" *
                      "operates on via CHEBOP.numVars.")
            nVars = 1
        else
            k = _chebop_maxIndexUsed(N.op, argpos)
            nVars = k == 0 ? 1 : k
        end
    end
    return nVars
end

"""
    bcType = getBCType(N)

Port of CHEBOP/GETBCTYPE: "bvp" (no N.BC), "periodic" (periodic conditions
only) or "general".
"""
function getBCType(N::ChebOp)
    if _isemptyval(N.bc)
        return "bvp"
    elseif _chebop_isperiodici(N.bc) && _isemptyval(N.lbc) && _isemptyval(N.rbc)
        return "periodic"
    else
        return "general"
    end
end

"""
    pref = determineDiscretization(N, lengthDom, pref)

Port of CHEBOP/DETERMINEDISCRETIZATION: resolve `pref.discretization`
"values" (CHEBCOLLOC2, or TRIGCOLLOC for periodic problems without
breakpoints) / "coeffs" (ULTRAS, or TRIGSPEC).  `lengthDom` is the number of
breakpoints (or a LINOP, whose domain length is used).  Returns a copy of
`pref`.
"""
function determineDiscretization(N::ChebOp, lengthDom, pref)
    lengthDom isa AbstractChebMatrix && (lengthDom = length(lengthDom.domain))
    pref = copy(pref)
    disc = pref.discretization
    if disc isa AbstractString || disc isa Symbol
        d = lowercase(String(disc))
        if d == "values"
            if _chebop_isperiodici(N.bc) && lengthDom < 3
                pref.discretization = trigcolloc
            else
                pref.discretization = chebcolloc2
            end
        elseif d == "coeffs"
            if _chebop_isperiodici(N.bc) && lengthDom < 3
                pref.discretization = trigspec
            else
                pref.discretization = ultraS
            end
        else
            cheb_error("CHEBFUN:CHEBOP:solvebvp:determineDiscretization",
                       "PREF.DISCRETIZATION should be VALUES or COEFFS.\n")
        end
    else
        if (disc === trigcolloc || disc === trigspec) && lengthDom > 2
            cheb_error("CHEBFUN:CHEBOP:solvebvp:breakpointsInDomain",
                       "Problems with periodic boundary conditions where breakpoints \n" *
                       "are present cannot be solved with the TRIGCOLLOC/TRIGSPEC class.\n" *
                       "Please change the discretization to CHEBCOLLOC1/2 or ULTRAS.")
        end
    end
    return pref
end

"""
    N, L = clearPeriodicBCs(N, L)

Port of the private CHEBOP/CLEARPERIODICBCS: remove periodic boundary
conditions from N and the constraints of L (TRIGCOLLOC/TRIGSPEC impose
periodicity through the basis).  Returns copies.
"""
function clearPeriodicBCs(N::ChebOp, L)
    if _isemptyval(N.bc)
        # Nothing to do.
    elseif N.bc isa AbstractString && lowercase(N.bc) == "periodic"
        N = copy(N)
        N.bc = nothing
        L = copy(L)
        L.constraint = nothing
        L.continuity = nothing
    else
        cheb_error("CHEBFUN:CHEBOP:clearPeriodicBCs:nonperiodic",
                   "TRIGCOLLOC only works with periodic boundary conditions.")
    end
    return N, L
end

"""
    funOut = chebop_vectorizeOp(funIn)

Port of the static CHEBOP.VECTORIZEOP.  MATLAB rewrites the string of an
anonymous function so that `*`, `/` and `^` become `.*`, `./` and `.^`.
Julia closures cannot be rewritten, so the function is returned unchanged:
write operators with dotted operations (`u.^2`, `f.*u`).  (Scalar
multiplication `a*u` and powers `u^2` of CHEBFUNs already work.)
"""
chebop_vectorizeOp(funIn) = funIn
