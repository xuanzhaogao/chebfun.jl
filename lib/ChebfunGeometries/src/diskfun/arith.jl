# Ports of @diskfun/plus.m, times.m, compose.m, complex.m (the other
# arithmetic methods of @diskfun -- minus, mtimes, rdivide, ldivide, mldivide,
# mrdivide, power, uminus, uplus, abs, sqrt, exp, log, sin, cos, tan, tand,
# sinh, cosh, tanh, real, imag, conj -- call the @separableApprox versions,
# which dispatch to the DISKFUN compose, plus and times below).

# ------------------------------------------------------------------- plus ----
"""
    plus(f, g)  /  f + g

Plus for DISKFUN objects (port of @diskfun/plus.m).  F and G can be scalars
or DISKFUN objects.  Two nonzero DISKFUNs are added by splitting them into
their plus/minus (even/odd) components and applying the compression plus
algorithm of @separableApprox to each pair; the terms accounting for a
nonzero value at the origin are added separately.
"""
function _diskfun_plus(f, g)
    if !(f isa DiskFun)                 # ??? + DISKFUN
        return plus(g, f)
    elseif _sa_isemptyarg(g)            # DISKFUN + []
        return f
    elseif isempty(f)                   # [] + DISKFUN
        return g
    elseif g isa Number                 # DISKFUN + DOUBLE
        g = compose(mtimes(0, f), +, g)   # promote double to object class.
        return plus(f, g)
    elseif !(g isa DiskFun)             # DISKFUN + ???
        cheb_error("DISKFUN:plus:unknown",
                   "Undefined function 'plus' for input arguments of type " *
                   "$(typeof(f)) and $(typeof(g)).")
    else                                # DISKFUN + DISKFUN
        # Domain Check:
        if !domainCheck(f, g)
            cheb_error("DISKFUN:plus:domain", "Inconsistent domains.")
        end

        # Check for zero DISKFUN objects:
        if iszero(f)
            return g
        elseif iszero(g)
            return f
        elseif isequal(f, uminus(g))
            return mtimes(0, f)
        else
            # Add together two nonzero DISKFUN objects:
            # The algorithm is as follows: Split f and g into their plus/minus
            # components.  Do the compression_plus algorithm described in
            # @separableApprox/compression_plus on each pair of plus and minus
            # components.

            # Check if the pole is non-zero.  If it is then we need to strip
            # out the column and row that deal with this in the plus piece
            # before doing compression plus.  The reason is that what we feed
            # compression plus needs to be zero at the poles if what is to be
            # returned is zero at the poles.  Including one column that is
            # non-zero at the poles can screw everything up.
            f, fPole = extractPole(f)
            g, gPole = extractPole(g)

            fp, fm = partition(f)
            gp, gm = partition(g)

            hp = _diskfun_plussa(fp, gp)
            r = numColumns(hp.cols)
            hp = copy(hp)
            hp.idxPlus = collect(1:r)
            # Indices or locations of the pivots do not make sense after a
            # compression plus, so we set them to NaN.
            hp.pivotLocations = fill(NaN, r, 2)  # This should be done at the separableApprox level.

            hm = copy(_diskfun_plussa(fm, gm))
            r = numColumns(hm.cols)
            hm.idxMinus = collect(1:r)
            hm.pivotLocations = fill(NaN, r, 2)

            if !isempty(fPole) || !isempty(gPole)
                # Set tolerance for determining if fPole+gPole=0.
                tol = eps() * max(vscale(f), vscale(g))
                g = _diskfun_addPoles(fPole, gPole, tol)
                # Handle the rare case that g is zero and hp is not empty
                if all(g.pivotValues .== 0) && !isempty(hp)
                    # Set g to empty diskfun
                    g = diskfun(nothing)
                end
                hp.cols = _diskfun_hcat(g.cols, hp.cols)
                hp.rows = _diskfun_hcat(g.rows, hp.rows)
                hp.pivotValues = _diskfun_vcatvals(g.pivotValues, hp.pivotValues)
                hp.pivotLocations = _diskfun_vcatlocs(g.pivotLocations, hp.pivotLocations)
                hp.idxPlus = collect(1:numColumns(hp.cols))
                hp.nonZeroPoles = !isempty(g)
            end

            # Put pieces back together.
            return combine(hp, hm)
        end
    end
end
plus(f::DiskFun, g::DiskFun) = _diskfun_plus(f, g)
plus(f::DiskFun, g::Union{Number,AbstractArray,Nothing}) = _diskfun_plus(f, g)
plus(f::Union{Number,AbstractArray,Nothing}, g::DiskFun) = _diskfun_plus(g, f)

# plus@separableApprox (MATLAB returns an empty DISKFUN's 0 columns).
_diskfun_plussa(f::DiskFun, g::DiskFun) =
    invoke(plus, Tuple{SeparableApprox,Any}, f, g)

numColumns(f::DiskFun) = numColumns(f.cols)

function _diskfun_addPoles(f::DiskFun, g::DiskFun, tol)
    if isempty(g)
        return f
    elseif isempty(f)
        return g
    end

    fmean = mean(f.rows)
    gmean = mean(g.rows)

    cols = plus(times(fmean / f.pivotValues[1], f.cols), times(gmean / g.pivotValues[1], g.cols))

    # If cols is numerically zero then return an empty result
    if norm(cols) <= tol
        fmean = 0.0
        gmean = 0.0
        pivot = 0.0
        nonZeroPoles = false
    else
        pivot = 1.0
        nonZeroPoles = true
    end

    f = copy(f)
    f.cols = plus(times(fmean / f.pivotValues[1], f.cols), times(gmean / g.pivotValues[1], g.cols))
    f.rows = chebfun(1, f.domain[1:2], "trig")
    f.pivotValues = pivot
    # No idea what indices or locations should be after plus
    f.pivotLocations = [NaN NaN]
    f.nonZeroPoles = nonZeroPoles
    return f
end

# ------------------------------------------------------------------ times ----
"""
    times(f, g)  /  f .* g

Pointwise multiplication for DISKFUN objects (port of @diskfun/times.m).
F or G may be a double.  The rank 1 case is done in low rank form and keeps
track of the parity of the terms (plus*plus = plus, plus*minus = minus,
minus*minus = plus).
"""
function times(f::DiskFun, g::DiskFun)
    # Grady's faster times for rank 1 functions:
    if length(f) == 1
        C, D, R = cdr(f; nargout = 3)
        h = copy(g)
        onesForC = sqrt.(abs.(D)) * ones(1, length(g))
        onesForR = sign.(D) * onesForC
        h.cols = times(mtimes(C, onesForC), g.cols)
        h.rows = times(mtimes(R, onesForR), g.rows)
        # Switch the parity terms if needed:
        # plus*plus = plus -> do nothing
        # plus*minus = minus -> do nothing
        # minus*minus = plus -> switch minus to plus
        # minus*plus = minus -> switch plus to minus
        if isempty(f.idxPlus)  # f is a minus
            h.idxMinus = g.idxPlus
            h.idxPlus = g.idxMinus
        end
        # Both terms have to be non-zero at the poles for the product to be
        # non-zero at the poles.
        h.nonZeroPoles = f.nonZeroPoles & g.nonZeroPoles
        return h
    elseif length(g) == 1
        return times(g, f)
    else
        # Let separableApprox deal with the multiplication
        return invoke(times, Tuple{SeparableApprox,Any}, f, g)
    end
end

# ---------------------------------------------------------------- compose ----
"""
    compose(f::DiskFun, op)
    compose(f::DiskFun, op, g)

Compose command for DISKFUN objects (port of @diskfun/compose.m), a wrapper
for the DISKFUN constructor.  `compose(f, op)` returns the DISKFUN that
approximates op(f); `compose(f, op, g)` approximates op(f, g) (f or g may be
numbers).  With a CHEBFUN `op` with one column the result approximates
op(f); with two columns it is a DISKFUNV.  With a CHEBFUN2 or a CHEBFUN2V
(two components) the composition is interpreted as op(real(f), imag(f)).
"""
function compose(f::DiskFun, op, varargin...)
    if op isa ChebFun
        # Composition OP(f) of DISKFUN f and CHEBFUN OP.
        if length(op.domain) > 2
            # If OP has several pieces, OP(DISKFUN) might be inaccurate.
            cheb_warn("CHEBFUN:DISKFUN:compose:pieces",
                      "The composition of a CHEBFUN with several pieces and a DISKFUN\n" *
                      "might be inaccurate.")
        end

        # Check that image(f) is contained in domain(OP).
        vals = minandmax2est(f)        # Estimate of image(f).
        tol = 100 * chebfun2eps() * max(vscale(f), mmaximum(vec([vscale(op);]))) *
              norm(f.domain, Inf)      # Tolerance.
        if !isSubset(vals, op.domain, tol)
            cheb_error("CHEBFUN:DISKFUN:COMPOSE:DomainMismatch",
                       "OP(F) is not defined, since image(F) is not contained in domain(OP).")
        end

        nColumns = size(op, 2)
        if nColumns == 1
            # Call constructor:
            return diskfun(VecOp((x, y) -> _diskfun_fevalop(op, feval(f, x, y))))
        elseif nColumns == 2
            # Extract columns of the CHEBFUN OP:
            op1 = op[:, 1]
            op2 = op[:, 2]
            # Call constructor:
            return diskfunv(VecOp((x, y) -> _diskfun_fevalop(op1, feval(f, x, y))),
                            VecOp((x, y) -> _diskfun_fevalop(op2, feval(f, x, y))))
        else
            # The CHEBFUN object OP has a wrong number of columns.
            cheb_error("CHEBFUN:DISKFUN:COMPOSE:Columns",
                       "The CHEBFUN object must have 1 or 2 columns.")
        end

    elseif op isa ChebFun2
        # Composition OP(f) of the DISKFUN f and CHEBFUN2 OP, interpreted as
        # OP(real(f), imag(f)).  For now DISKFUNs are real, but this might
        # change in the future.

        # Check that image(f) is contained in domain(OP).
        vals = minandmax2est(f)        # Estimate of image(f).
        tol = 100 * chebfun2eps() * max(vscale(f), vscale(op)) *
              norm(f.domain, Inf)      # Tolerance.
        if !isSubset(vals, op.domain[1:2], tol)
            cheb_error("CHEBFUN:DISKFUN:COMPOSE:DomainMismatch2",
                       "OP(F) is not defined, since image(F) is not contained in domain(OP).")
        end

        # Call constructor:
        # (MATLAB evaluates real(f) and imag(f) inside the function handle,
        # i.e. constructs them at every evaluation; they are computed once.)
        fr = real(f)
        fi = imag(f)
        return diskfun(VecOp((x, y) -> feval(op, feval(fr, x, y), feval(fi, x, y))))

    elseif op isa ChebFun2v
        # Composition OP(f) of the DISKFUN object f and the CHEBFUN2V OP with
        # two components, interpreted as OP(real(f), imag(f)).
        # For now DISKFUNs are real, but this might change in the future.

        # Check that OP has two components:
        if op.nComponents != 2
            cheb_error("CHEBFUN:DISKFUN:COMPOSE:C2VnComponents",
                       "The Chebfun2v objects must have two components.")
        end

        # Get the components:
        op1 = op.components[1]
        op2 = op.components[2]

        # Check that image(f) is contained in domain(OP).
        vals = minandmax2est(f)        # Estimate of image(f).
        tol = 100 * chebfun2eps() * max(vscale(f), vscale(op)) *
              norm(f.domain, Inf)      # Tolerance.
        if !isSubset(vals, op1.domain[1:2], tol)
            cheb_error("CHEBFUN:DISKFUN:COMPOSE:DomainMismatch2v",
                       "OP(F) is not defined, since image(F) is not contained in domain(OP).")
        end

        # Call constructor:
        fr = real(f)
        fi = imag(f)
        return diskfunv(VecOp((x, y) -> feval(op1, feval(fr, x, y), feval(fi, x, y))),
                        VecOp((x, y) -> feval(op2, feval(fr, x, y), feval(fi, x, y))))

    elseif length(varargin) == 0
        # OP has one input variable.
        ff = f
        return diskfun(VecOp((x, y) -> _sa_applyop(op, feval(ff, x, y, "polar"))), "polar")

    elseif length(varargin) == 1
        # OP has two input variables.
        return _diskfun_compose2(f, op, varargin[1])
    else
        # Not sure what to do, error:
        cheb_error("CHEBFUN:DISKFUN:COMPOSE:OP", "NARGIN(OP) not correct.")
    end
end

# compose(f, op, g) with f a number (MATLAB compose(double, op, diskfun)).
compose(f::Number, op, g::DiskFun) = _diskfun_compose2(f, op, g)

function _diskfun_compose2(f, op, g)
    if g isa Number     # promote
        gc = g
        g = diskfun((x, y) -> gc + 0 * x)
    end

    if f isa Number     # promote
        fc = f
        f = diskfun((x, y) -> fc + 0 * x)
    end

    ff = f
    gg = g
    return diskfun(VecOp((x, y) -> _sa_applyop(op, feval(ff, x, y, "polar"),
                                               feval(gg, x, y, "polar"))), "polar")
end

# MATLAB op(V) for a CHEBFUN op and a numeric array V (shape kept).
function _diskfun_fevalop(op::ChebFun, V)
    V isa Number && return feval(op, V)
    out = feval(op, vec(V))
    return reshape(out, size(V))
end

"""
    complex(f::DiskFun, ...)

Complex-valued diskfuns are currently not supported: an error (port of
@diskfun/complex.m).
"""
Base.complex(f::DiskFun, varargin...) =
    cheb_error("CHEBFUN:DISKFUN:COMPLEX:notSupported",
               "Complex-valued diskfuns are currently not supported.")
Base.complex(f::DiskFun) = complex(f, nothing)
