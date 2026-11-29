# Evaluation of "function handles" (MATLAB `feval(op, x)` with vector x).

"""
    evalop(op, x::AbstractVector) -> Matrix

Evaluate the operator/function `op` at the column of points `x` and return an
n x m Matrix (m > 1 for array-valued functions), exactly like MATLAB's
`feval(op, x)` for a vectorised function handle.

* `op::VecOp`             -> `op.f(x)` (vectorised call)
* `op` a Chebfun object   -> `feval(op, x)`
* any other callable      -> evaluated pointwise, `op.(x)`.  If each value is a
                             vector/tuple of length m, the result is n x m.
* `op::Number`            -> constant
"""
function evalop(op, x::AbstractVector)
    vals = map(v -> _evalpt(op, v), x)
    return _stackvals(vals, length(x))
end

# MATLAB returns NaN (sin(Inf)) or a complex value (sqrt(-1), log(-2)) where
# Julia's real functions throw DomainError.  On a DomainError, re-evaluate at
# the complex point: NaN if the result is NaN, real if its imaginary part is 0.
function _evalpt(op, v)
    try
        return op(v)
    catch e
        (e isa DomainError && v isa Real) || rethrow()
        y = try
            op(complex(float(v)))
        catch
            return NaN
        end
        return _evalpt_narrow(y)
    end
end
_evalpt_narrow(y::Number) = (isnan(real(y)) || isnan(imag(y))) ? NaN : (imag(y) == 0 ? real(y) : y)
_evalpt_narrow(y::AbstractArray) = map(_evalpt_narrow, y)
_evalpt_narrow(y::Tuple) = map(_evalpt_narrow, y)
_evalpt_narrow(y) = y
evalop(op::VecOp, x::AbstractVector) = _tomatrix_n(op.f(x), length(x))
evalop(op::Number, x::AbstractVector) = floatmat(fill(op, length(x)))
evalop(op::AbstractVecOrMat{<:Number}, x::AbstractVector) =
    cheb_error("CHEBFUN:evalop:numeric", "Cannot evaluate numeric data as a function.")
evalop(op, x::Number) = evalop(op, [x])

function _stackvals(vals::AbstractVector, n::Integer)
    n == 0 && return zeros(0, 0)
    v1 = first(vals)
    if v1 isa Number
        return floatmat(collect(vals))
    elseif v1 isa Union{AbstractVector,Tuple,AbstractMatrix}
        m = length(v1)
        T = any(v -> any(z -> z isa Complex, v), vals) ? ComplexF64 : Float64
        out = Matrix{T}(undef, n, m)
        for i in 1:n
            vi = vals[i]
            length(vi) == m || cheb_error("CHEBFUN:evalop:arraySize",
                                          "Array-valued function returned values of inconsistent size.")
            for j in 1:m
                out[i, j] = vi[j]
            end
        end
        return narrowreal(out)
    else
        return floatmat(collect(vals))
    end
end

function _tomatrix_n(v, n)
    if v isa Number
        return floatmat(fill(v, n))
    elseif v isa AbstractVector
        if length(v) == n
            return floatmat(v)
        elseif n == 1
            return floatmat(reshape(v, 1, :))
        end
        return floatmat(v)
    elseif v isa AbstractMatrix
        return floatmat(v)
    end
    return floatmat(v)
end

"""
    applyelem(op, V)

Apply a scalar function handle `op` elementwise to an array `V` of values
(MATLAB `feval(op, V)` with a vectorised handle).  VecOps and Chebfun objects
are called on the whole array.
"""
applyelem(op, V::AbstractArray) = op.(V)
applyelem(op::VecOp, V::AbstractArray) = op.f(V)
applyelem(op, V::AbstractArray, W::AbstractArray) = op.(V, W)
applyelem(op::VecOp, V::AbstractArray, W::AbstractArray) = op.f(V, W)

"""
    opcompose(op, map)

Return the op `x -> op(map(x))`, preserving vectorisation for VecOps.
"""
opcompose(op, map) = x -> op(map(x))
opcompose(op::VecOp, map) = VecOp(x -> op.f(map.(x)))
