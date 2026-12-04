# Port of @chebfun/vander.m.

"""
    A = vander(f, n)

Vandermonde array-valued CHEBFUN (port of @chebfun/vander.m): an
array-valued CHEBFUN whose `n` columns are powers of the CHEBFUN `f`, that is
`A[:, j] = f.^(n-j)`, j = 1...n (as MATLAB's built-in `vander`).
"""
function vander(f::ChebFun, n::Integer)
    if f.isTransposed || numColumns(f) > 1
        cheb_error("CHEBFUN:CHEBFUN:vander:row",
                   "Input must be a scalar-valued column CHEBFUN.")
    end

    # Initialise a cell for storage:
    A = Vector{Any}(undef, n)
    # The first column (F^0 = 1):
    A[1] = chebfun(1, f.domain)
    # Loop over the remaining columns:
    for j in 1:n-1
        A[j+1] = times(f, A[j])
    end
    # Concatenate the columns to create an array-valued CHEBFUN:
    A = horzcat(A...)
    # Reverse the columns to be consistent with MATLAB's built-in vander():
    A = fliplr(A)
    return A
end
