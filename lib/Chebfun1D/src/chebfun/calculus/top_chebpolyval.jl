"""
    chebpolyval(p, x::ChebFun)

Evaluate the Chebyshev series with descending coefficients `p` at a
scalar-valued ChebFun `x`. Each column of `p` defines a separate series.
The result preserves the orientation of `x`.
"""
function chebpolyval(p, x::AbstractChebfun)
    if !(p isa Number || p isa AbstractArray{<:Number})
        cheb_error("CHEBFUN:chebpolyval:firstArg",
                   "First input argument must be a vector or a matrix.")
    end
    coeffs = reverse(_tomat(p); dims = 1)

    if all(>(1), size(x))
        cheb_error("CHEBFUN:chebpolyval:columnInput",
                   "For non-numeric types CHEBPOLYVAL supports only scalar-valued X.")
    end

    if (p isa AbstractVector && isempty(p)) || size(coeffs, 2) == 0
        return Float64[]
    end

    isTransposed = _cat_isTransposed(x)
    if isTransposed
        x = transpose(x)
    end

    y = Float64[]
    for c in eachcol(coeffs)
        y = horzcat(y, _chebfun_clenshaw(x, c))
    end
    if isTransposed
        y = transpose(y)
    end
    return y
end

# The scalar recurrence in chebtech.clenshaw, evaluated in ChebFun arithmetic.
function _chebfun_clenshaw(x, c)
    bk1 = 0 * x
    bk2 = bk1
    x = 2 * x
    n = length(c) - 1
    for k in (n+1):-2:3
        bk2 = c[k] + x .* bk1 - bk2
        bk1 = c[k-1] + x .* bk2 - bk1
    end
    if isodd(n)
        tmp = bk1
        bk1 = c[2] + x .* bk1 - bk2
        bk2 = tmp
    end
    return c[1] + 0.5 * x .* bk1 - bk2
end
