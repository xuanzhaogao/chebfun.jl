# Ports of the arithmetic methods of @spherefun: plus (structure preserving
# addition of the even and odd parts), times, compose.  The remaining
# arithmetic and elementary functions (minus, mtimes, rdivide, ldivide,
# mrdivide, mldivide, power, abs, sqrt, exp, log, sin, cos, tan, tand, sinh,
# cosh, tanh, real, imag, uminus, uplus) are the @separableApprox methods,
# which call SPHEREFUN's compose/plus/times.

# ------------------------------------------------------------------- plus ----
"""
    plus(f, g)  /  f + g

Plus for SPHEREFUN objects (port of @spherefun/plus.m).  F and G may be
scalars or SPHEREFUN objects.  The plus (even) and minus (odd) parts are
added separately by the SEPARABLEAPPROX compression plus, the pole terms are
combined, and the result is projected onto BMC-I symmetry.
"""
function plus(f::SphereFun, g)
    if _sa_isemptyarg(g)                  # SPHEREFUN + []
        return f
    elseif isempty(f)                     # [] + SPHEREFUN
        return g
    elseif g isa Number                   # SPHEREFUN + DOUBLE
        g = compose(mtimes(0, f), +, g)   # promote double to object class.
        return plus(f, g)
    elseif !(g isa SphereFun)             # SPHEREFUN + ???
        cheb_error("SPHEREFUN:plus:unknown",
                   "Undefined function 'plus' for input arguments of type " *
                   "$(typeof(f)) and $(typeof(g)).")
    else                                  # SPHEREFUN + SPHEREFUN
        # Domain Check:
        if !domainCheck(f, g)
            cheb_error("SPHEREFUN:plus:domain", "Inconsistent domains.")
        end

        # Check for zero SPHEREFUN objects:
        if iszero(f)
            return g
        elseif iszero(g)
            return f
        elseif isequal(f, uminus(g))
            return mtimes(0, f)
        else
            # Remove the pole terms (they are combined separately):
            f, fPole = extractPole(f)
            g, gPole = extractPole(g)

            # Separate the even (plus) and odd (minus) parts:
            fp, fm = partition(f)
            gp, gm = partition(g)

            # Add the plus parts:
            hp = _spherefun_saplus(fp, gp)
            r = _spherefun_ncols(hp.cols)
            hp = copy(hp)
            hp.idxPlus = collect(1:r)
            hp.pivotLocations = fill(NaN, r, 2)  # This should be done at the separableApprox level.

            # Add the minus parts:
            hm = _spherefun_saplus(fm, gm)
            r = _spherefun_ncols(hm.cols)
            hm = copy(hm)
            hm.idxMinus = collect(1:r)
            hm.pivotLocations = fill(NaN, r, 2)

            # Add the pole terms back in:
            if !isempty(fPole) || !isempty(gPole)
                tol = 10 * eps() * max(vscale(f), vscale(fPole), vscale(g), vscale(gPole))
                g = _spherefun_addPoles(fPole, gPole, tol)
                if iszero(g) && !isempty(hp)
                    g = SphereFun()
                end
                hp.cols = _spherefun_hcat(g.cols, hp.cols)
                hp.rows = _spherefun_hcat(g.rows, hp.rows)
                hp.pivotValues = vcat(g.pivotValues, hp.pivotValues)
                hp.pivotLocations = _spherefun_vcatlocs(g.pivotLocations, hp.pivotLocations)
                hp.idxPlus = collect(1:_spherefun_ncols(hp.cols))
                hp.nonZeroPoles = g.nonZeroPoles
            end
            h = combine(hp, hm)

            # Ensure the result has BMC-I symmetry:
            return projectOntoBMCI(h)
        end
    end
end
plus(f::Union{Number,Nothing,AbstractArray{<:Number}}, g::SphereFun) = plus(g, f)  # ??? + SPHEREFUN
plus(f::SphereFun, g::AbstractChebMatrix) = invoke(plus, Tuple{SphereFun,Any}, f, g)
plus(f::SphereFun, g::SphereFun) = invoke(plus, Tuple{SphereFun,Any}, f, g)
plus(f::SphereFun, g::SeparableApprox) = invoke(plus, Tuple{SphereFun,Any}, f, g)
plus(f::SeparableApprox, g::SphereFun) = invoke(plus, Tuple{SeparableApprox,Any}, f, g)
# (Resolve ambiguities with the CHEBFUN2V and ADCHEBFUN2 methods.)
plus(f::AdChebFun2, g::SphereFun) = invoke(plus, Tuple{AdChebFun2,SeparableApprox}, f, g)
plus(f::ChebFun2v, g::SphereFun) = invoke(plus, Tuple{ChebFun2v,SeparableApprox}, f, g)
plus(f::SphereFun, g::AdChebFun2) = invoke(plus, Tuple{SeparableApprox,AdChebFun2}, f, g)

# MATLAB plus@separableApprox(f, g) on SPHEREFUN arguments.
_spherefun_saplus(f::SphereFun, g::SphereFun) = invoke(plus, Tuple{SeparableApprox,Any}, f, g)

# Combine the pole terms f and g (each a rank-1 SPHEREFUN or empty).
function _spherefun_addPoles(f::SphereFun, g::SphereFun, tol)
    if isempty(g)
        return f
    elseif isempty(f)
        return g
    end
    # The rows of the pole terms are constant: take their means.
    fmean = mean(f.rows)
    gmean = mean(g.rows)
    cols = plus(mtimes(fmean / f.pivotValues[1], f.cols), mtimes(gmean / g.pivotValues[1], g.cols))
    if norm(cols) <= tol
        fmean = 0.0
        gmean = 0.0
        pivot = 0.0
    else
        pivot = 1.0
    end
    f = copy(f)
    f.cols = plus(mtimes(fmean / f.pivotValues[1], f.cols), mtimes(gmean / g.pivotValues[1], g.cols))
    f.rows = chebfun("1", f.domain[1:2], "trig")
    f.pivotValues = pivot
    f.pivotLocations = [NaN NaN]
    dom = f.domain
    fpole1 = feval(f.cols, dom[3])
    fpole2 = feval(f.cols, dom[4])
    if abs(fpole1) > tol || abs(fpole2) > tol
        f.nonZeroPoles = true
    else
        f.nonZeroPoles = false
    end
    return f
end

# ------------------------------------------------------------------ times ----
"""
    times(f, g)  /  f .* g

Pointwise multiplication of SPHEREFUN objects (port of @spherefun/times.m):
a fast product when one factor has rank 1 (keeping track of the parity of
the terms), otherwise the SEPARABLEAPPROX method (the constructor).
"""
function times(f::SphereFun, g::SphereFun)
    if length(f) == 1
        C, D, R = cdr(f; nargout = 3)
        h = copy(g)
        onesForC = sqrt.(abs.(D)) * ones(1, length(g))
        onesForR = sign.(D) * onesForC
        h.cols = times(mtimes(C, onesForC), g.cols)
        h.rows = times(mtimes(R, onesForR), g.rows)
        if isempty(f.idxPlus)  # f is a minus
            h.idxMinus = g.idxPlus
            h.idxPlus = g.idxMinus
        end
        h.nonZeroPoles = f.nonZeroPoles & g.nonZeroPoles
        return h
    elseif length(g) == 1
        return times(g, f)
    else
        return invoke(times, Tuple{SeparableApprox,SeparableApprox}, f, g)
    end
end

# ---------------------------------------------------------------- compose ----
"""
    compose(f::SphereFun, op)
    compose(f::SphereFun, op, g)

Compose command for SPHEREFUN objects (port of @spherefun/compose.m).
`compose(f, op)` returns the SPHEREFUN that approximates `op(f)`; `op` is a
function of one variable, a CHEBFUN (with 1 column; with 3 columns the
result is a SPHEREFUNV), a CHEBFUN2 (op(real(f), imag(f))) or a CHEBFUN2V
with three components (a SPHEREFUNV).  `compose(f, op, g)` approximates
`op(f, g)` (f or g may be numbers).
"""
function compose(f::SphereFun, op, varargin...)
    if _sa_isemptyarg(op)
        return f
    elseif isempty(f)
        return op
    elseif op isa ChebFun
        # Composition OP(f) of SPHEREFUN object f and CHEBFUN OP
        if length(op.domain) > 2
            # If OP has several pieces, OP(SPHEREFUN) might be inaccurate.
            cheb_warn("CHEBFUN:SPHEREFUN:compose:pieces",
                      "The composition of a CHEBFUN with several pieces and a SPHEREFUN\n" *
                      "might be inaccurate.")
        end
        # Check that image(f) is contained in domain(OP).
        vals = minandmax2est(f)         # Estimate of image(f).
        tol = 100 * chebfun2eps() * max(vscale(f), mmaximum(vec([vscale(op);]))) *
              norm(f.domain, Inf)       # Tolerance.
        if !isSubset(vals, op.domain, tol)
            cheb_error("CHEBFUN:SPHEREFUN:COMPOSE:DomainMismatch",
                       "OP(F) is not defined, since image(F) is not contained in domain(OP).")
        end
        nColumns = size(op, 2)
        if nColumns == 1
            # Call constructor:
            ff = f
            return spherefun(VecOp((x, y) -> _sa_fevalshape(op, feval(ff, x, y))), f.domain)
        elseif nColumns == 3
            # Extract columns of the CHEBFUN OP:
            op1 = op[:, 1]
            op2 = op[:, 2]
            op3 = op[:, 3]
            ff = f
            # Call SPHEREFUNV constructor:
            return spherefunv(VecOp((x, y) -> _sa_fevalshape(op1, feval(ff, x, y))),
                              VecOp((x, y) -> _sa_fevalshape(op2, feval(ff, x, y))),
                              VecOp((x, y) -> _sa_fevalshape(op3, feval(ff, x, y))))
        else
            # The CHEBFUN object OP has a wrong number of columns.
            cheb_error("CHEBFUN:SPHEREFUN:COMPOSE:Columns",
                       "The CHEBFUN object must have 1 or 3 columns.")
        end
    elseif op isa ChebFun2
        # Composition OP(f) of SPHEREFUN object f and CHEBFUN2 OP.
        # Check that image(f) is contained in domain(OP).
        vals = minandmax2est(f)         # Estimate of image(f).
        tol = 100 * chebfun2eps() * max(vscale(f), vscale(op)) *
              norm(f.domain, Inf)       # Tolerance.
        if !isSubset(vals, op.domain[1:2], tol)
            cheb_error("CHEBFUN:SPHEREFUN:COMPOSE:DomainMismatch2",
                       "OP(F) is not defined, since image(F) is not contained in domain(OP).")
        end
        # Call constructor:
        realf = real(f)
        imagf = imag(f)
        return spherefun(VecOp((x, y) -> _sa_evalarrays(op, feval(realf, x, y), feval(imagf, x, y))),
                         f.domain)
    elseif op isa ChebFun2v
        # Composition OP(f) of SPHEREFUN object f and CHEBFUN2V OP.
        if op.nComponents != 3
            cheb_error("CHEBFUN:SPHEREFUN:COMPOSE:C2VnComponents",
                       "The Chebfun2v objects must have three components.")
        end
        # Extract the components of OP:
        op1 = op.components[1]
        op2 = op.components[2]
        op3 = op.components[3]
        # Check that image(f) is contained in domain(OP).
        vals = minandmax2est(f)         # Estimate of image(f).
        tol = 100 * chebfun2eps() * max(vscale(f), mmaximum(vec([vscale(op);]))) *
              norm(f.domain, Inf)       # Tolerance.
        if !isSubset(vals, op1.domain[1:2], tol)
            cheb_error("CHEBFUN:SPHEREFUN:COMPOSE:DomainMismatch2v",
                       "OP(F) is not defined, since image(F) is not contained in domain(OP).")
        end
        # Call SPHEREFUNV constructor:
        realf = real(f)
        imagf = imag(f)
        return spherefunv(VecOp((x, y) -> _sa_evalarrays(op1, feval(realf, x, y), feval(imagf, x, y))),
                          VecOp((x, y) -> _sa_evalarrays(op2, feval(realf, x, y), feval(imagf, x, y))),
                          VecOp((x, y) -> _sa_evalarrays(op3, feval(realf, x, y), feval(imagf, x, y))))
    elseif length(varargin) == 0
        # OP has one input variable.
        # Call constructor:
        ff = f
        return spherefun(VecOp((x, y) -> _sa_applyop(op, feval(ff, x, y))), f.domain)
    elseif length(varargin) == 1
        # OP has two input variables.
        return _spherefun_compose2(f, op, varargin[1])
    else
        # Not sure what to do, error:
        cheb_error("CHEBFUN:SPHEREFUN:COMPOSE:OP", "NARGIN(OP) not correct.")
    end
end

# compose(f, op, g) with f a number (MATLAB compose(double, op, spherefun)).
compose(f::Number, op, g::SphereFun) = _spherefun_compose2(f, op, g)

function _spherefun_compose2(f, op, g)
    if g isa Number     # promote
        gc = g
        g = spherefun(VecOp((x, y, z) -> gc .+ 0 .* x), f.domain)
    end
    if f isa Number     # promote
        fc = f
        f = spherefun(VecOp((x, y, z) -> fc .+ 0 .* x), g.domain)
    end
    # Call constructor:
    ff = f
    gg = g
    return spherefun(VecOp((x, y) -> _sa_applyop(op, feval(ff, x, y), feval(gg, x, y))), f.domain)
end
