# Port of @blockFunction: converts a LINBLOCK into a callable function
# suitable for application to a CHEBFUN.

"""
    blockFunction(L::LinBlock)
    blockFunction(func)
    blockFunction(nothing)

Port of the BLOCKFUNCTION constructor.  With a LINBLOCK, the block's stack is
evaluated with a dummy BLOCKFUNCTION, which gives the BLOCKFUNCTION whose
`func` applies the operator to a CHEBFUN.  With a function, a BLOCKFUNCTION
holding it.  With `nothing` (MATLAB `[]`), an empty BLOCKFUNCTION on the
default domain.
"""
function blockFunction(arg)
    if arg === nothing || (arg isa AbstractArray && isempty(arg))
        pref = cheboppref()
        return BlockFunction(nothing, Float64.(pref.domain))
    elseif arg isa LinBlock
        # Convert the given linBlock to its function form by evaluating its
        # stack.
        L = arg
        dummy = blockFunction(nothing)
        dummy.domain = L.domain
        return L.stack(dummy)
    else
        return BlockFunction(arg, Float64[])
    end
end

"""Port of blockFunction/compose: `u -> compose(g, u)` (i.e., `u(g(x))`)."""
compose(A::BlockFunction, g) = blockFunction(u -> compose(g, u))

"""Port of blockFunction/cumsum: `u -> cumsum(u, m)`."""
Base.cumsum(A::BlockFunction, m) = blockFunction(u -> cumsum(u, m))

"""Port of blockFunction/diff: `u -> diff(u, m)`."""
Base.diff(A::BlockFunction, m) = blockFunction(z -> diff(z, m))

"""Port of blockFunction/eye: the identity `z -> z`."""
eye(A::BlockFunction) = blockFunction(z -> z)

"""Port of blockFunction/feval: `u -> feval(u, location[, 'left'/'right'])`."""
function feval(A::BlockFunction, location, direction)
    if direction < 0
        return blockFunction(u -> feval(u, location, "left"))
    elseif direction > 0
        return blockFunction(u -> feval(u, location, "right"))
    else
        return blockFunction(u -> feval(u, location))
    end
end

"""Port of blockFunction/inner: `z -> f' * z`."""
inner(A::BlockFunction, f) = blockFunction(z -> mtimes(adjoint(f), z))

"""Port of blockFunction/mtimes: composition of BLOCKFUNCTIONs."""
function mtimes(A::Union{Number,BlockFunction}, B::BlockFunction)
    if A isa Number
        Bf = B.func
        return blockFunction(z -> _cm_mtimes(A, Bf(z)))
    else
        Af = A.func
        Bf = B.func
        return blockFunction(z -> Af(Bf(z)))
    end
end
Base.:*(A::Union{Number,BlockFunction}, B::BlockFunction) = mtimes(A, B)

"""Port of blockFunction/mult: `z -> f .* z` (with scalar expansion)."""
function mult(A::BlockFunction, f)
    # Note, we wrap this in a nested function to support scalar expansion.
    function mytimes(f, z)
        # Allow scalar expansion.
        if size(f, 2) == 1
            cols = Any[times(f, _blockFunction_col(z, k)) for k in 1:size(z, 2)]
            return length(cols) == 1 ? cols[1] : horzcat(cols...)
        else
            return times(f, z)
        end
    end
    return blockFunction(z -> mytimes(f, z))
end

# z(:,k) for a CHEBFUN (or a number).
_blockFunction_col(z::Number, k) = z
_blockFunction_col(z, k) = size(z, 2) == 1 ? z : extractColumns(z, k)

"""Port of blockFunction/plus."""
function plus(A::BlockFunction, B::BlockFunction)
    Af = A.func
    Bf = B.func
    return blockFunction(z -> _cm_plus(Af(z), Bf(z)))
end
Base.:+(A::BlockFunction, B::BlockFunction) = plus(A, B)

"""Port of blockFunction/outer: `z -> f * (g*z)`."""
outer(A::BlockFunction, f, g) = blockFunction(z -> mtimes(f, mtimes(g, z)))

"""Port of blockFunction/sum: `z -> sum(z)`."""
Base.sum(A::BlockFunction) = blockFunction(z -> sum(z))

"""Port of blockFunction/uminus."""
function uminus(A::BlockFunction)
    Af = A.func
    return blockFunction(z -> _cm_uminus(Af(z)))
end
Base.:-(A::BlockFunction) = uminus(A)
uplus(A::BlockFunction) = A

"""Port of blockFunction/zero: the function returning a zero scalar."""
Base.zero(A::BlockFunction) = blockFunction(u -> 0)

"""Port of blockFunction/zeros: the function returning the zero CHEBFUN."""
function Base.zeros(A::BlockFunction)
    dom = A.domain
    return blockFunction(z -> chebfun(0, dom))
end

"""
    fred(kernel, A::BlockFunction[, oneVar])

Port of @blockFunction/fred.m: the Fredholm integral operator
`(F*v)(x) = int(K(x,y) v(y), y = a..b)` as a BLOCKFUNCTION.  With `oneVar`
("onevar"), `K(x)` is called with the vector of points.
"""
function fred(kernel, A::BlockFunction, oneVar = false)
    oneVar = _linop_onevar(oneVar)
    k = oneVar ? ((x, y) -> kernel(x)) : kernel
    dom = A.domain
    return blockFunction(z -> _blockFunction_applyFred(z, dom, k))
end

_linop_onevar(v::Bool) = v
_linop_onevar(v::Number) = v != 0
_linop_onevar(v::Union{AbstractString,Symbol}) = true
_linop_onevar(::Nothing) = false

function _blockFunction_applyFred(u, d, kernel)
    # At each x, do an adaptive quadrature.  Result can be resolved relative
    # to norm(u).
    nrmu = norm(u)
    int = x -> sum(chebfun(y -> feval(u, y) * kernel(x, y), d))
    return chebfun(int, d, "sampleTest", false, "resampling", "off", "vscale", nrmu)
end

"""
    volt(kernel, A::BlockFunction[, oneVar])

Port of @blockFunction/volt.m: the Volterra integral operator
`(V*v)(x) = int(K(x,y) v(y), y = a..x)` as a BLOCKFUNCTION.
"""
function volt(kernel, A::BlockFunction, oneVar = false)
    oneVar = _linop_onevar(oneVar)
    k = oneVar ? ((x, y) -> kernel(x)) : kernel
    dom = A.domain
    return blockFunction(z -> _blockFunction_applyVolt(z, dom, k))
end

function _blockFunction_applyVolt(u, dom, kernel)
    # At each x, do an adaptive quadrature.
    nrmu = max(1, norm(u))
    p = chebfunpref(MStruct(techPrefs = MStruct(sampleTest = false)))
    breaks = dom[2:end-1]
    function integral(x)
        if abs(x - dom[1]) < eps()
            return 0.0
        else
            tmp = chebfun(y -> feval(u, y) * kernel(x, y), [dom[1]; breaks[breaks .< x]; x],
                          p, "vscale", nrmu)
            return sum(tmp)
        end
    end
    return chebfun(integral, [dom[1]; breaks; dom[end]], "sampleTest", 0, "chebkind", 1)
end
