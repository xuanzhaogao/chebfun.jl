# Port of @chebfun/real.m, imag.m, conj.m, complex.m, angle.m, hypot.m,
# atan2.m, atan2d.m, unwrap.m.

"""
    real(F)

Port of @chebfun/real.m: real part of a chebfun.
"""
function real(F::ChebFun)
    isempty(F) && return F
    F = copy(F)
    F.pointValues = real.(F.pointValues)
    F.funs = [real(fk) for fk in F.funs]
    return F
end
real(F::Quasimatrix) = _arith_map(real, F)

"""
    imag(F)

Port of @chebfun/imag.m: imaginary part of a chebfun.
"""
function imag(F::ChebFun)
    isempty(F) && return F
    F = copy(F)
    F.pointValues = imag.(F.pointValues)
    F.funs = [imag(fk) for fk in F.funs]
    return F
end
imag(F::Quasimatrix) = _arith_map(imag, F)

"""
    conj(F)

Port of @chebfun/conj.m: complex conjugate of a chebfun.
"""
function conj(F::ChebFun)
    F = copy(F)
    F.pointValues = conj.(F.pointValues)
    F.funs = [conj(fk) for fk in F.funs]
    return F
end
conj(F::Quasimatrix) = _arith_map(conj, F)

"""
    complex(A, B)

Port of @chebfun/complex.m: `A + im*B` for real chebfuns (or scalars) `A`
and `B`; `complex(A)` returns `A`.
"""
function complex(A::AbstractChebfun, B::Union{AbstractChebfun,Number})
    _complex_check(A, B)
    return plus(A, B isa Number ? im * B : mtimes(im, B))
end
function complex(A::Number, B::AbstractChebfun)
    _complex_check(A, B)
    return plus(A, mtimes(im, B))
end
function complex(A::AbstractChebfun)
    if !isreal(A)
        cheb_error("CHEBFUN:CHEBFUN:complex:AisNotReal", "Real input A must be real.")
    end
    return A
end
function _complex_check(A, B)
    if !isreal(A)
        cheb_error("CHEBFUN:CHEBFUN:complex:AisNotReal", "Real input A must be real.")
    elseif !isreal(B)
        cheb_error("CHEBFUN:CHEBFUN:complex:BisNotReal", "Imaginary input B must be real.")
    end
end

"""
    angle(f, pref=chebfunpref())

Port of @chebfun/angle.m: phase angle of a chebfun, `atan2(imag(f), real(f))`.
"""
angle(f::AbstractChebfun, pref = nothing) = atan2(imag(f), real(f), _arith_pref(pref))

"""
    hypot(f, g, pref=chebfunpref())

Port of @chebfun/hypot.m: `sqrt(abs(f).^2 + abs(g).^2)` computed without
over/underflow (breakpoints are introduced at the roots of `f` and `g`).
"""
function hypot(f::AbstractChebfun, g::AbstractChebfun, pref = nothing)
    pref = _arith_pref(pref)
    # Add breaks at the roots of f and g:
    f = addBreaksAtRoots(f, pref)
    g = addBreaksAtRoots(g, pref)
    # Call COMPOSE:
    return compose(f, mhypot, g, pref)    # (MATLAB-exact hypot)
end

"""
    atan2(y, x, pref=chebfunpref())   /  atan(y, x)

Port of @chebfun/atan2.m: four-quadrant inverse tangent of the real chebfuns
`y` and `x`.  Breakpoints are introduced where `y = 0` and `x < 0` (the jumps
of the result) and at common roots of `x` and `y`.
"""
function atan2(y::AbstractChebfun, x::AbstractChebfun, pref = nothing)
    pref = _arith_pref(pref)
    if !isreal(y) || !isreal(x)
        cheb_error("CHEBFUN:CHEBFUN:atan2:real", "Inputs ust be real.")
    end
    numColsY = numColumns(y)
    numColsX = numColumns(x)
    if numColsY != numColsX
        cheb_error("CHEBFUN:CHEBFUN:atan2:dim", "Quasimatrix dimensions must agree.")
    end
    yc = num2cell(y)
    xc = num2cell(x)
    return _arith_fromcols([_atan2_columnAtan(yc[k], xc[k], pref) for k in eachindex(yc)])
end
atan(y::AbstractChebfun, x::AbstractChebfun) = atan2(y, x)

function _atan2_columnAtan(y::ChebFun, x::ChebFun, pref)
    pref = chebfunpref(pref)
    # We'll need to extrapolate here:
    pref.techPrefs.extrapolate = true
    # Tolerance:
    tol = 2 * eps() * max(maximum(vscale(y)), maximum(vscale(x)))
    # Ensure y and x have the same breakpoints:
    x, y = overlap(x, y)
    # Find the roots of y (where atan2 has a jump if x < 0):
    ry = vec(roots(y))
    ry = ry[.!(narrowreal(_arith_fevalvec(x, ry)) .> tol)]
    # If y has a zero FUN, include the roots of x on that interval:
    rx = Float64[]
    for k in eachindex(y.funs)
        if mtrue(iszero(y.funs[k]))
            rx = [rx; vec(roots(x.funs[k]))]
        end
    end
    # Remove duplicates:
    r = munique([ry; rx])
    nr = length(r) + 1
    while nr != length(r) && !isempty(r)
        nr = length(r)
        r = r[.!([diff(r) .< tol; false])]
    end
    # Introduce new breakpoints:
    if !isempty(r)
        newDom = munique([x.domain; r])
        x = restrict(x, newDom)
        y = restrict(y, newDom)
    end
    # Call COMPOSE:
    p = compose(x, (xv, yv) -> atan(yv, xv), y, pref)
    # Fix values at the origin:
    if !isempty(r)
        idx = (abs.(x.pointValues) .< tol) .& (abs.(y.pointValues) .< tol)
        if any(idx)
            pv = copy(p.pointValues)
            pv[idx] .= 0
            p = copy(p)
            p.pointValues = pv
        end
    end
    return p
end

# feval of a (scalar-valued) chebfun at a vector of points, as a Vector.
_arith_fevalvec(f::ChebFun, x::AbstractVector) = isempty(x) ? Float64[] : vec(_arith_fevalmat(f, x))

"""
    atan2d(y, x, pref=chebfunpref())

Port of @chebfun/atan2d.m: `(180/pi)*atan2(y, x)`.
"""
atan2d(y::AbstractChebfun, x::AbstractChebfun, args...) = mtimes(180 / pi, atan2(y, x, args...))

"""
    unwrap(p, jumpTol=pi)

Port of @chebfun/unwrap.m: unwrap the phase of a piecewise chebfun `p` by
adding multiples of 2*pi to its pieces so that jumps of size (a multiple of)
2*pi at the breakpoints are removed (only jumps larger than `jumpTol`).
"""
unwrap(p::AbstractChebfun, jumpTol = pi) = _arith_map(pk -> _unwrap_columnUnwrap(pk, jumpTol), p)

function _unwrap_columnUnwrap(p::ChebFun, jumpTol)
    # Trivial case:
    if isempty(p) || length(p.funs) == 1
        return p
    end
    if size(p.funs[1], 2) > 1
        cheb_error("CHEBFUN:CHEBFUN:unwrap:array",
                   "UNWRAP() does not support array-valued CHEBFUN objects.")
    end
    # Tolerance:
    vs = vscale(p)
    tol = 100 * eps() * vs
    # Get the left and right values at each breakpoint:
    lvals = vec(_arith_fevalmat(p, p.domain, "left"))
    rvals = vec(_arith_fevalmat(p, p.domain, "right"))
    pv = vec(p.pointValues)
    # Check if the pointValues are the left or right values:
    idxl = abs.(pv .- lvals) .< 100 * tol
    idxr = abs.(pv .- rvals) .< 100 * tol
    # Find the jumps that are multiples of 2*jumpTol:
    # (As in MATLAB, mymod stacks the four columns and returns the minimum of
    # all entries, so idx1 is a scalar.)
    idx1 = _unwrap_mymod(abs.(lvals .- rvals), 2 * jumpTol) < tol
    idx2 = abs.(lvals .- rvals) .> tol
    idx = idx1 .& idx2
    # Shift by the appropriate amount:
    scale = mround.((lvals .- rvals) ./ (2 * jumpTol))
    shift = cumsum(idx .* scale .* 2 .* jumpTol)
    p = copy(p)
    p.funs = Fun[j == 1 ? p.funs[1] : plus(p.funs[j], shift[j]) for j in eachindex(p.funs)]
    # Update the pointValues:
    # (Sequentially, as in MATLAB: the 'right' values are evaluated after the
    # 'left' ones have been stored.)
    if any(idxl)
        vl = vec(_arith_fevalmat(p, p.domain[idxl], "left"))
        newpv = Matrix{promote_type(eltype(p.pointValues), eltype(vl))}(p.pointValues)
        newpv[idxl, 1] = vl
        p.pointValues = newpv
    end
    if any(idxr)
        vr = vec(_arith_fevalmat(p, p.domain[idxr], "right"))
        newpv = Matrix{promote_type(eltype(p.pointValues), eltype(vr))}(p.pointValues)
        newpv[idxr, 1] = vr
        p.pointValues = newpv
    end
    # Merge at the breakpoints where jumps were removed:
    return merge(p, findall(idx))
end

# MATLAB mod (mod(x, 0) = x).
_unwrap_mmod(x, y) = y == 0 ? x : mod(x, y)
function _unwrap_mymod(f::AbstractVector, g)
    return minimum([abs.(_unwrap_mmod.(f, g)); abs.(_unwrap_mmod.(f, -g));
                    abs.(_unwrap_mmod.(-f, g)); abs.(_unwrap_mmod.(-f, -g))])
end
