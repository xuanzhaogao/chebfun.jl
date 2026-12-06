# Port of @chebop/linearize.m, linop.m and islinear.m.

"""
    L = linearize(N[, u[, x[, linCheckFlag[, paramReshapeFlag]]]])
    L, res, isLinear, u = linearize(N, ...; nargout = 4)

Port of CHEBOP/LINEARIZE: the LINOP `L` of the Frechet derivative of the
CHEBOP `N` at `u` (default: the zero function), including the linearized
boundary conditions and constraints.  `x` is the independent variable (built
if `nothing`).  With `linCheckFlag = 1` an empty LINOP is returned as soon as
a nonlinear part is found.  With `paramReshapeFlag = 1` (default), unknowns
that are never differentiated or integrated (while others are) are treated
as scalar parameters.

`res` is the residual `N.op(x, u)` (CHEBFUN or CHEBMATRIX), `isLinear` a
4-vector of Bools (op, lbc, rbc, bc linear?) and `u` the CHEBMATRIX of
CHEBFUNs and scalars that N was linearized around.
"""
function linearize(N::ChebOp, u = nothing, x = nothing, linCheckFlag = nothing,
                   paramReshapeFlag = nothing; nargout::Int = 1)
    # Start by assuming that N is linear.
    isLinear = trues(4)

    # The domain that the problem is specified on.
    dom = N.domain

    # Construct the zero function on N.DOMAIN to linearize around if no U was
    # passed.
    if _chebop_isempty(u)
        # Initialise a zero CHEBFUN:
        zeroFun = chebfun(0, dom)
        # Find out how many unknown variables N acts on.
        nVars = numVars(N)
        # Wrap in a cell and call repmat() to get correct dimensions
        u = Any[zeroFun for k in 1:nVars]
    else
        if u isa AbstractChebMatrix
            nVars = size(u, 1)
        elseif u isa ChebFun || u isa Quasimatrix
            nVars = numColumns(u)
        else
            nVars = numel(u)
        end
    end

    # Construct the independent variable X if needed.
    if _isemptyval(x)
        x = chebfun(t -> t, dom)
    end

    # By default, set LINCHECKFLAG to 0.
    if _isemptyval(linCheckFlag)
        linCheckFlag = 0
    end

    # By default, set PARAMRESHAPEFLAG to 1.
    if _isemptyval(paramReshapeFlag)
        paramReshapeFlag = 1
    end

    # Convert the linearization variable to cell-array form:
    if u isa AbstractChebMatrix
        u = collect(Any, vec(u.blocks))
    end
    if isnumeric_op(u)
        u = Any[chebfun(v, N.domain) for v in vec(collect(u))]
    end
    if !(u isa AbstractVector && !(u isa AbstractVector{<:Number}))
        u = Any[u]
    else
        u = collect(Any, u)
    end

    # Support single input argument for autonomous scalar problems:
    if nargin(N) == 1
        N = copy(N)
        op1 = N.op
        N.op = (x, u) -> op1(u)
    end

    # If nargin(N) == 2, but the dimension of the initial guess passed is
    # greater than 1, we are working with the (x,u) -> [diff(u[1]) + u[2]; ...]
    # syntax. Need to make the code aware of this.
    if nargin(N) == 2 && numel(u) > 1
        nVars = numel(u)
        cellArg = true
    else
        cellArg = false
    end

    # Convert each element in the cell-array U to an ADCHEBFUN, and seed the
    # derivative so it'll be of correct dimensions (i.e. correct block-size).
    # Blocks corresponding to functions (i.e., CHEBFUNs) will be square, wheres
    # the derivative blocks of scalars will by 1xINF.
    isFun = Bool[!isnumeric_op(v) for v in u]
    for k in 1:nVars
        u[k] = seed(adchebfun(u[k], N.domain), k, isFun)
    end

    # Evaluate N.op to get a linearisation of the differential equation. The
    # output will be the ADCHEBFUN NU (an array of ADCHEBFUNs for systems).
    Nu = try
        if cellArg
            # No need to expand the cell U.
            feval(N, x, u)
        else
            # Need to expand the cell U.
            feval(N, x, u...)
        end
    catch ME
        if ME isa ChebfunError &&
                (ME.identifier == "CHEBFUN:CHEBTECH:extrapolate:nansInfs" ||
                 ME.identifier == "CHEBFUN:CHEBFUN:rdivide:columnRdivide:divisionByZeroChebfun")
            cheb_error("CHEBFUN:CHEBOP:linearize:invalidInitialGuess",
                       "Failed to evaluate operator on the initial guess passed (or the " *
                       "one constructed \nby CHEBOP). A potential cause might be " *
                       "division by a zero CHEBFUN. Please supply\na valid initial " *
                       "guess via the 'init' field of the CHEBOP.")
        else
            rethrow()
        end
    end
    # Did the user specify the problem using old-school concatenation?
    szNu = _chebop_adsize(Nu)
    if szNu[1] < szNu[2]
        cheb_warn("CHEBFUN:CHEBOP:linearize:vertcatOp",
                  "N.op should return a column vector.\n" *
                  "Row vectors are deprecated and may not be supported in future releases.")
    end
    NuEl = _chebop_adelements(Nu)

    # Construct a LINOP L by vertically concatenating the derivatives stored in
    # NU.
    L = linop(_chebop_vertcat(Any[el.jacobian for el in NuEl]))

    # Construct the residual by vertically concatenating all functions stored
    # in NU. RES will be a CHEBMATRIX (or a CHEBFUN for scalar problems).
    # (As in MATLAB, VERTCAT of CHEBFUNs gives a CHEBMATRIX, also for a single
    # CHEBFUN.)
    res = _chebop_vertcatFunc(Any[el.func for el in NuEl])

    # Linearity information:
    isLinear[1] = all(el -> all(_chebop_truthy, el.linearity), NuEl)

    # If N is nonlinear, and we were looking to only test linearity, return.
    if mtrue(linCheckFlag) && !all(isLinear)
        L = linop()
        return _chebop_nargout((L, res, isLinear, nothing), nargout)
    end

    # Merge the domains of L obtained from evaluating the operator part above,
    # with the domain of N, as we want to respect the breakpoints originally
    # assigned to N (when its domain was defined)
    L.domain = domain_merge(L.domain, dom)

    # Deal with parameterized problems: any variable that is never
    # differentiated or integrated while others are is a parameter.
    notDiff = L.isNotDiffOrInt .!= 0
    isParam = vec(any(.!notDiff) .& all(notDiff, dims = 1))

    # If we have any parameters involved that are still thought to be
    # functions, and we did not get a U passed in to linearize around, we
    # reseed the corresponding variables.
    if all(isFun) && any(isParam) && mtrue(paramReshapeFlag)
        # We've found a parameterised problem, but weren't informed by u0.
        # Reseed the final numParam variables as constants and linearize
        # again:
        u = Any[b.func for b in u]
        for k in findall(isParam)
            u[k] = feval(u[k], L.domain[1]) # Convert to a scalar.
        end
        return linearize(N, u, x, linCheckFlag; nargout = nargout)
    end

    # Add BCs.

    # Initialise an empty LINOPCONSTRAINT.
    BC = linopConstraint()

    # Linearize left boundary condition:
    if !_isemptyval(N.lbc)
        BC, isLinLeft = _chebop_linearizeLRbc(N.lbc, u, dom[1], BC, cellArg)
        isLinear[2] = isLinLeft
    end

    # Linearize right boundary condition:
    if !_isemptyval(N.rbc)
        BC, isLinRight = _chebop_linearizeLRbc(N.rbc, u, dom[end], BC, cellArg)
        isLinear[3] = isLinRight
    end

    # Evaluate and linearise the remaining constraints. We need to treat the
    # N.BC quite differently from N.LBC and N.RBC
    if !_isemptyval(N.bc)
        if _chebop_isperiodic(N.bc)
            # Apply periodic boundary conditions:
            contConds = deriveContinuity(L, dom, true)
            contConds = contConds.continuity
            BC = append(BC, contConds.functional, contConds.values)
            isLinear[4] = true
        else
            # Before we evaluate the function, we need to ensure to contract
            # the derivative of any scalar ADCHEBFUN (hit the JACOBIAN field
            # of the parameters with an evaluation functional, so that the
            # derivatives collapse to the correct dimensions).
            if !all(isFun)
                # Create an evaluation operator for the left endpoint of the
                # domain.
                E = functionalBlock_feval(dom[1], dom)
                for paramCounter in findall(.!isFun)
                    up = shallowcopy(u[paramCounter])
                    up.jacobian = E * up.jacobian
                    u[paramCounter] = up
                end
            end

            # Evaluate. The output, BCU, will be an ADCHEBFUN.
            if _chebop_nargin(N.bc) == 1
                bcU = N.bc(u...)
            elseif cellArg
                bcU = N.bc(x, u)
            else
                bcU = N.bc(x, u...)
            end

            # Ensure conditions were concatenated vertically, not
            # horizontally.
            bcU = _chebop_checkConcat(bcU)
            bcEl = _chebop_adelements(bcU)

            # Gather all residuals of evaluating N.BC in one column vector.
            vals = reduce(vcat, Any[vec(collect(_chebop_tonum(el.func))) for el in bcEl])

            # Loop through the conditions and append to the BC object.
            for k in 1:length(bcEl)
                J = bcEl[k].jacobian
                BC = append(BC, J, vals[k])
                jumps = bcEl[k].jumpLocations
                L = addGivenJumpAt(L, _isemptyval(jumps) ? Float64[] : jumps)
            end

            # Update linearity information.
            isLinear[4] = all(el -> all(_chebop_truthy, el.linearity), bcEl)

            # Update domain:
            L.domain = domain_merge(L.domain, BC.functional.domain)
        end
    end

    # If N is nonlinear, and we were looking to only test linearity, return.
    if mtrue(linCheckFlag) && !all(isLinear)
        L = linop()
        return _chebop_nargout((L, res, isLinear, nothing), nargout)
    end

    # Append all constraints to the LINOP returned.
    L.constraint = BC

    # Cast the cell U back to a CHEBMATRIX, consisting of CHEBFUNs and
    # scalars.
    if nargout == 4
        for k in 1:nVars
            u[k] = u[k].func
        end
        u = chebmatrix(reshape(u, :, 1))
    end

    return _chebop_nargout((L, res, isLinear, u), nargout)
end

# MATLAB isempty for values that may be [] (nothing), arrays, CHEBMATRIX or
# CHEBFUN objects.
_chebop_isempty(v) = _isemptyval(v)
_chebop_isempty(v::AbstractChebMatrix) = isempty(v)
_chebop_isempty(v::Union{ChebFun,Quasimatrix}) = isempty(v)

# Return the first NARGOUT outputs (a single output is returned as itself).
_chebop_nargout(t::Tuple, nargout::Int) = nargout <= 1 ? t[1] : t[1:min(nargout, length(t))]

# MATLAB all() on linearity entries (numbers or Bools).
_chebop_truthy(v) = v != 0

# The elements of an ADCHEBFUN array (MATLAB linear indexing, column-major)
# or of a single ADCHEBFUN.
_chebop_adelements(a::AbstractArray) = collect(Any, vec(a))
_chebop_adelements(a::Tuple) = collect(Any, a)
_chebop_adelements(a) = Any[a]

# MATLAB size() of an ADCHEBFUN array.
_chebop_adsize(a::AbstractVector) = (length(a), 1)
_chebop_adsize(a::AbstractMatrix) = size(a)
_chebop_adsize(a) = (1, 1)

# MATLAB vertcat of the elements of a cell (a single element is returned as
# itself).
function _chebop_vertcat(items::AbstractVector)
    length(items) == 1 && return items[1]
    if all(v -> v isa Number, items)
        return collect(items)
    end
    return vcat(items...)
end

# MATLAB vertcat(f.func) of the function parts of an ADCHEBFUN array: a
# numeric vector if all are numbers, otherwise a CHEBMATRIX (chebfun/vertcat
# returns a CHEBMATRIX even for a single CHEBFUN).
function _chebop_vertcatFunc(items::AbstractVector)
    if all(v -> v isa Number, items)
        return length(items) == 1 ? items[1] : collect(items)
    end
    return chebmatrix(reshape(collect(Any, items), :, 1))
end

_chebop_tonum(v::Number) = v
_chebop_tonum(v::AbstractArray{<:Number}) = v
_chebop_tonum(v) = v

# Linearize left and right boundary conditions.
Base.@nospecializeinfer function _chebop_linearizeLRbc(@nospecialize(op), u, evalPoint, BC, cellArg)
    # Evaluate N.lbc or N.rbc. The output will be the ADCHEBFUN LRBC. In case
    # of systems, LRBC will be an array of ADCHEBFUNs. We need different
    # calling sequences depending on whether N has a cell-argument or not.
    if cellArg
        # No need to expand the cell U
        lrBC = op(u)
    else
        # Need to expand the cell U
        lrBC = op(u...)
    end

    # Ensure conditions were concatenated vertically, not horizontally
    lrBC = _chebop_checkConcat(lrBC)
    lrEl = _chebop_adelements(lrBC)

    # Loop through the components of LRBC.
    for k in 1:length(lrEl)
        # Obtain the kth element of the ADCHEBFUN array.
        lrBCk = lrEl[k]
        # Evaluate the function at the endpoint
        lrBCk = feval(lrBCk, evalPoint)
        # Add the new condition to the LINOPCONSTRAINT BC.
        BC = append(BC, lrBCk.jacobian, lrBCk.func)
    end

    # Return linearity information
    isLinLR = all(el -> all(_chebop_truthy, el.linearity), lrEl)
    return BC, isLinLR
end

# Ensure conditions were concatenated vertically, not horizontally.
function _chebop_checkConcat(bc)
    if bc isa AbstractMatrix && size(bc, 2) > 1
        cheb_warn("CHEBFUN:CHEBOP:linearize:bcConcat",
                  "CHEBOP conditions should be vertically concatenated with\n" *
                  "a ';', not horizontally with a ','. Horizontal concatenation may\n" *
                  "not be supported in future releases.")
        bc = permutedims(bc)
    end
    return bc
end

"""
    L = linop(N::ChebOp)
    L, f, FAIL = linop(N; nargout = 3)

Port of CHEBOP/LINOP: the LINOP of a linear CHEBOP `N` (linearized around
N.init), and the affine part `f` (so that N(u) = L*u + f).  An error is
thrown if N is nonlinear, unless `nargout = 3`, in which case `FAIL` is true.
"""
function linop(N::ChebOp; nargout::Int = 1)
    # Linearize, but only check for linearity.
    linCheck = 1
    L, f, isLinear = linearize(N, N.init, nothing, linCheck; nargout = 3)
    FAIL = !all(isLinear)
    if FAIL && nargout < 3
        cheb_error("CHEBFUN:CHEBOP:linop:nonlinear",
                   "This does not appear to be a linear operator.")
    end
    # We need the constraints to be of the form B*u = b, not B*u - b = 0:
    L = copy(L)
    L.constraint = -L.constraint
    return nargout == 1 ? L : (nargout == 2 ? (L, f) : (L, f, FAIL))
end

"""
    out = islinear(N[, u])

Port of CHEBOP/ISLINEAR: a 4-vector of Bools (is N.op, N.lbc, N.rbc, N.bc
linear?), linearizing around `u` (default: zero).  Not-differentiable
operators give `false`.
"""
function islinear(N::ChebOp, u = nothing)
    try
        _, _, out = linearize(N, u, nothing, 0; nargout = 3)
        return out
    catch ME
        if ME isa ChebfunError &&
                (occursin("notDifferentiable", ME.identifier) ||
                 ME.identifier == "CHEBFUN:CHEBOP:linearize:invalidInitialGuess")
            return false
        else
            rethrow()
        end
    end
end
