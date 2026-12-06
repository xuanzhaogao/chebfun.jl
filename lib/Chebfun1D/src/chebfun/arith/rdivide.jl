# Port of @chebfun/rdivide.m and ldivide.m.

"""
    rdivide(f, g, pref=chebfunpref())     /  f ./ g

Port of @chebfun/rdivide.m: pointwise right divide of chebfuns and/or
scalars.  Breakpoints are introduced at the roots of `g` (the result may then
have singularities, represented by SINGFUNs).  Division by a chebfun with an
identically zero piece, or by zero, is an error.
"""
rdivide(f::AbstractChebfun, g::AbstractChebfun, pref = nothing) = _rdivide(f, g, pref)
rdivide(f::AbstractChebfun, g::_CFNum, pref = nothing) = _rdivide(f, g, pref)
rdivide(f::_CFNum, g::AbstractChebfun, pref = nothing) = _rdivide(f, g, pref)

function _rdivide(f, g, pref)
    # Trivial empty case:
    if _arith_isempty(f) || _arith_isempty(g)
        return ChebFun()
    end
    # Trivial zero numerator case:
    if _arith_isnum(f) && !any(x -> x != 0, f)
        return times(0, g)
    end
    pref = _arith_pref(pref)

    if f isa AbstractChebfun && g isa AbstractChebfun
        if numColumns(f) != numColumns(g)
            if numColumns(f) == 1
                gc = _rdivide_columns(g)
                return _arith_fromcols([rdivide(f, gc[k]) for k in eachindex(gc)])
            elseif numColumns(g) == 1
                fc = _rdivide_columns(f)
                return _arith_fromcols([rdivide(fc[k], g) for k in eachindex(fc)])
            else
                cheb_error("CHEBFUN:CHEBFUN:rdivide:quasi",
                           "Chebfun quasimatrix dimensions must agree.")
            end
        end
        if f isa ChebFun && g isa ChebFun
            if !isPeriodicTech(f.funs[1]) && isPeriodicTech(g.funs[1])
                g = chebfun(g, g.domain, "tech", get(f.funs[1], :tech))
            elseif isPeriodicTech(f.funs[1]) && !isPeriodicTech(g.funs[1])
                f = chebfun(f, f.domain, "tech", get(g.funs[1], :tech))
            end
            return _rdivide_columnRdivide(f, g, pref)
        else
            fc = mat2cell(f)
            gc = mat2cell(g)
            return _arith_fromcols([_rdivide_columnRdivide(fc[k], gc[k], pref) for k in eachindex(fc)])
        end
    elseif f isa AbstractChebfun
        _arith_isnum(g) || cheb_error("CHEBFUN:CHEBFUN:rdivide:unknown",
                                      "Undefined function 'rdivide' for these input types.")
        numColsF = numColumns(f)
        numelF = _arith_numel(f)
        numelG = length(g)
        if numColsF == 1
            return _rdivide_columnRdivide(f, g, pref)
        elseif numelG == 1
            return _arith_fromcols([_rdivide_columnRdivide(_arith_col(f, k), _arith_scalar(g), pref)
                                    for k in 1:numelF])
        elseif numelG == numColsF
            if f isa ChebFun
                return _rdivide_columnRdivide(f, g, pref)
            else
                fc = mat2cell(f)
                gv = vec(collect(g))
                return _arith_fromcols([_rdivide_columnRdivide(fc[k], gv[k], pref) for k in 1:numColsF])
            end
        else
            cheb_error("CHEBFUN:CHEBFUN:rdivide:dim",
                       "Chebfun quasimatrix dimensions must agree.")
        end
    else
        _arith_isnum(f) || cheb_error("CHEBFUN:CHEBFUN:rdivide:unknown",
                                      "Undefined function 'rdivide' for these input types.")
        numColsG = numColumns(g)
        numelF = length(f)
        fv = f isa Number ? [f] : vec(collect(f))
        if numColsG == 1
            h = [_rdivide_columnRdivide(fv[k], g, pref) for k in 1:numelF]
            return quasi2cheb(_arith_fromcols(h))
        elseif numelF == 1
            gc = mat2cell(g)
            h = _arith_fromcols([_rdivide_columnRdivide(fv[1], gc[k], pref) for k in 1:numColsG])
            return _rdivide_tryquasi2cheb(h)
        elseif numelF == numColsG
            gc = mat2cell(g)
            h = _arith_fromcols([_rdivide_columnRdivide(fv[k], gc[k], pref) for k in 1:numColsG])
            return _rdivide_tryquasi2cheb(h)
        else
            cheb_error("CHEBFUN:CHEBFUN:rdivide:dim",
                       "Chebfun quasimatrix dimensions must agree.")
        end
    end
end

# MATLAB `h(k) = rdivide(f, g(k))` loops over the columns of g.
_rdivide_columns(g::ChebFun) = cheb2cell(g)
_rdivide_columns(g::Quasimatrix) = g.columns

# MATLAB `try h = quasi2cheb(h); catch, end`.
function _rdivide_tryquasi2cheb(h)
    try
        return quasi2cheb(h)
    catch
        return h
    end
end

_rdivide_invalid_breakpoint(h, f, g, tol) =
    (isnan(h) & !(isnan(f) | isnan(g))) | (isinf(h) & (abs(f) < tol))

function _rdivide_columnRdivide(f, g, pref)
    # Trivial case:
    if _arith_isnum(g)
        if any(==(0), g)
            cheb_error("CHEBFUN:CHEBFUN:rdivide:columnRdivide:divisionByZero",
                       "Division by zero.")
        end
        return times(f, _arith_isscalar(g) ? 1 / _arith_scalar(g) : 1 ./ _arith_row(g))
    end

    # Check for zero FUNs:
    for k in eachindex(g.funs)
        if mtrue(iszero(g.funs[k]))
            cheb_error("CHEBFUN:CHEBFUN:rdivide:columnRdivide:divisionByZeroChebfun",
                       "Division by CHEBFUN with identically zero FUN.")
        end
    end

    # Add breaks at the roots of g:
    g = addBreaksAtRoots(g, pref)

    if f isa AbstractChebfun
        # Check the domains:
        if !domainCheck(f, g)
            cheb_error("CHEBFUN:CHEBFUN:rdivide:columnRdivide:domain", "Inconsistent domains.")
        end
        if xor(f.isTransposed, g.isTransposed)
            cheb_error("CHEBFUN:CHEBFUN:rdivide:columnRdivide:dim",
                       "Matrix dimension do not agree (transposed)")
        end
        # Make sure that f and g have the same breakpoints:
        f, g = overlap(f, g)
        h = copy(g)
        h.funs = [rdivide(f.funs[k], g.funs[k]) for k in eachindex(g.funs)]
        h.pointValues = f.pointValues ./ g.pointValues
        # Fix the pointValues at removable singularities / zero numerators:
        hpv = h.pointValues
        fpv = f.pointValues
        gpv = g.pointValues
        vsf = rowmat(vscale(f))
        tol = 100 * chebfuneps() .* vsf
        idx = _rdivide_invalid_breakpoint.(hpv, fpv, gpv, tol)
        if any(idx)
            pvavg = (_arith_fevalmat(h, h.domain, "left") .+
                     _arith_fevalmat(h, h.domain, "right")) ./ 2
            T = promote_type(eltype(hpv), eltype(pvavg))
            hpv = Matrix{T}(hpv)
            hpv[idx] = pvavg[idx]
            h.pointValues = hpv
        end
    else
        h = copy(g)
        fr = f isa Number ? f : _arith_row(f)
        h.funs = [rdivide(fr, gk) for gk in g.funs]
        h.pointValues = fr ./ g.pointValues
    end
    return h
end

"""
    ldivide(f, g)   /  f .\\ g

Port of @chebfun/ldivide.m: `rdivide(g, f)`.
"""
ldivide(f::AbstractChebfun, g::AbstractChebfun) = rdivide(g, f)
ldivide(f::AbstractChebfun, g::_CFNum) = rdivide(g, f)
ldivide(f::_CFNum, g::AbstractChebfun) = rdivide(g, f)
