"""
    K = intmat(N, p=1, dom=[-1,1])

Port of intmat.m: the p-fold integration matrix mapping values at N (or
N = [m, n]) Chebyshev points to values of the p-th indefinite integral at
m points.  Requires chebfun construction from a matrix of values and
`cumsum(f::ChebFun, p)`.
"""
function intmat(N, varargin...)
    p = 1
    dom = [-1.0, 1.0]
    if N isa Number || length(N) == 1
        n = Int(N isa Number ? N : N[1])
        m = n
    else
        m = Int(N[1])
        n = Int(N[2])
    end
    for v in varargin
        if v isa Number
            p = Int(v)
        elseif v isa AbstractArray{<:Number}
            dom = floatvec(v)
        else
            cheb_error("CHEBFUN:intmat:unknown", "Unknown input of type $(typeof(v)).")
        end
    end
    K = chebfun(eye(n), dom)
    K = cumsum(K, p)
    return feval(K, chebpts(m, dom))
end
