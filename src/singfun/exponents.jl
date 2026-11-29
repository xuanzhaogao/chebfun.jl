# Manipulation of the exponents of a SINGFUN.  Ports of @singfun/
# cancelExponents.m, simplifyExponents.m, extractBoundaryRoots.m,
# replaceBoundaryRoots.m and simplify.m.

"""
    cancelExponents(f::SingFun)

Port of @singfun/cancelExponents.m: if the smooth part of `f` vanishes at an
endpoint where the exponent is negative, extract the corresponding roots of
the smooth part to cancel the singularity.
"""
function cancelExponents(f::SingFun)
    exps = get(f, :exponents)
    if size(f, 2) > 2
        cheb_error("CHEBFUN:SINGFUN:cancelExponent:arrayvalued",
                   "SINGFUN dfoes not support array-valued techs.")
    end
    # Boundary values of the smooth part:
    boundaryVals = [_sf_scalar(lval(f.smoothPart)), _sf_scalar(rval(f.smoothPart))]
    tol = 100 * eps() * _sf_scalar(vscale(f.smoothPart))
    # Negative exponents with a vanishing smooth part at the endpoint:
    ind = (exps .< 0) .& (abs.(boundaryVals) .< tol)
    if any(ind)
        # Number of roots to extract (a 2x1 column, as in MATLAB):
        numRoots = reshape(-exps .* ind, 2, 1)
        f = extractBoundaryRoots(f, numRoots)[1]
    end
    return f
end

"""
    simplifyExponents(f::SingFun)

Port of @singfun/simplifyExponents.m: set exponents that are numerically
zero to zero and move integer parts >= 1 of the exponents into the smooth
part.
"""
function simplifyExponents(f::SingFun)
    exps = copy(get(f, :exponents))
    # Tolerance for exponents:
    tol = 100 * eps() * _sf_scalar(vscale(f.smoothPart))
    # Zero out the small exponents:
    exps[abs.(exps) .< tol] .= 0
    f = copy(f)
    f.exponents = exps
    # Exponents which are (almost) integers:
    idx = abs.(mround(exps) .- exps) .< tol
    exps[idx] = mround(exps[idx])
    # Exponents greater than or equal to 1:
    ind = exps .>= 1 - tol
    if !any(ind)
        return f
    end
    # Exponents of the new SINGFUN:
    newExps = copy(exps)
    newExps[ind] = exps[ind] .- floor.(exps[ind])
    # Integer powers to be absorbed by the smooth part:
    pow = exps .- newExps
    mult = singfun_constructSmoothPart(x -> fdpow(x + 1, pow[1]) * fdpow(1 - x, pow[2]),
                                       nothing, nothing)
    f.smoothPart = times(f.smoothPart, mult)
    f.exponents = newExps
    return f
end

"""
    extractBoundaryRoots(f::SingFun, numRoots) -> (f, rootsLeft, rootsRight)

Port of @singfun/extractBoundaryRoots.m: extract the boundary roots of the
smooth part (see `extractBoundaryRoots` of the smooth part; `numRoots` is a
2 x 1 matrix) and add them to the exponents.  As for the SMOOTHFUN method,
all three MATLAB outputs are returned as a tuple.
"""
function extractBoundaryRoots(f::SingFun, varargin...)
    sp, rootsLeft, rootsRight = extractBoundaryRoots(f.smoothPart, varargin...)
    f = copy(f)
    f.smoothPart = sp
    f.exponents = f.exponents .+ [_sf_scalar(rootsLeft), _sf_scalar(rootsRight)]
    return f, rootsLeft, rootsRight
end

"""
    replaceBoundaryRoots(f::SingFun)

Port of @singfun/replaceBoundaryRoots.m: move the integer parts of exponents
>= 1 into the smooth part.
"""
function replaceBoundaryRoots(f::SingFun)
    exps = get(f, :exponents)
    ind = exps .>= 1
    if !any(ind)
        return f
    end
    newExps = copy(exps)
    newExps[ind] = exps[ind] .- floor.(exps[ind])
    pow = exps .- newExps
    mult = singfun_constructSmoothPart(x -> fdpow(x + 1, pow[1]) * fdpow(1 - x, pow[2]),
                                       nothing, nothing)
    f = copy(f)
    f.smoothPart = times(f.smoothPart, mult)
    f.exponents = newExps
    return f
end

"""
    simplify(f::SingFun, tol=nothing)

Port of @singfun/simplify.m: simplify the smooth part (with tolerance `tol`
if given) and the exponents.
"""
function simplify(f::SingFun, tol = nothing)
    f = copy(f)
    if tol !== nothing
        f.smoothPart = simplify(f.smoothPart, tol)
    else
        f.smoothPart = simplify(f.smoothPart)
    end
    return simplifyExponents(f)
end
