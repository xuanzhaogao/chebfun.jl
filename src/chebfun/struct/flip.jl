# @chebfun/fliplr.m and @chebfun/flipud.m.

"""
    fliplr(F)

Port of @chebfun/fliplr.m.  For a row CHEBFUN `F` on `[a, b]`, the CHEBFUN
`G(x) = F(a + b - x)`; for an array-valued column CHEBFUN or a column
quasimatrix, the order of the columns is reversed.
"""
function fliplr(F::AbstractChebfun)
    if isempty(F)
        return F
    end
    if numel(F) > 1 && !_quasimatrix_col(F, 1).isTransposed
        idx = reverse(1:numColumns(F))
        return _quasimatrix_new(F.columns[idx])
    end
    return _quasimatrix_new(ChebFun[_fliplr_columnFliplr(c) for c in _quasimatrix_cols(F)])
end

function _fliplr_columnFliplr(f::ChebFun)
    if !f.isTransposed
        f = copy(f)
        # Flip the columns of an array-valued chebfun:
        f.funs = Fun[fliplr(g) for g in f.funs]
        # Flip the pointValues:
        f.pointValues = fliplr(f.pointValues)
        return f
    end
    # Transpose f and call FLIPUD():
    return transpose(flipud(transpose(f)))
end

"""
    flipud(F)

Port of @chebfun/flipud.m.  For a column CHEBFUN `F` on `[a, b]`, the
CHEBFUN `G(x) = F(a + b - x)`; for an array-valued row CHEBFUN or a row
quasimatrix, the order of the rows is reversed.
"""
function flipud(F::AbstractChebfun)
    if isempty(F)
        return F
    end
    if numel(F) > 1 && _quasimatrix_col(F, 1).isTransposed
        idx = reverse(1:numColumns(F))
        return _quasimatrix_new(F.columns[idx])
    end
    return _quasimatrix_new(ChebFun[_flipud_columnFlipud(c) for c in _quasimatrix_cols(F)])
end

function _flipud_columnFlipud(f::ChebFun)
    if f.isTransposed
        # Transpose f and call FLIPLR():
        return transpose(fliplr(transpose(f)))
    end
    f = copy(f)
    # Reverse and translate the breakpoints.
    newDomain = .-reverse(f.domain) .+ (f.domain[1] + f.domain[end])
    # Reverse the order of the corresponding pointValues:
    f.pointValues = flipud(f.pointValues)
    # Reverse the order of FUNs, and the FUNs themselves.
    funs = f.funs[end:-1:1]
    f.funs = Fun[changeMap(flipud(funs[k]), newDomain[k:k+1]) for k in eachindex(funs)]
    # Apply the new domain to the chebfun:
    f.domain = newDomain
    return f
end
