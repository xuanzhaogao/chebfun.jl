# Port of @spherefunv/spherefunv.m (the SPHEREFUNV constructor) and
# @spherefunv/isempty.m.

"""
    F = spherefunv(f, g, h)
    F = spherefunv(f, g, h, "vectorize")
    F = spherefunv([f, g, h])

SPHEREFUNV class for representing vector-valued functions on the unit
sphere (port of @spherefunv/spherefunv.m).  The three components (the
Cartesian x, y, z components of the vector field) may be SPHEREFUN objects,
functions of (x, y, z) or (lambda, theta) (passed to `spherefun`), CHEBFUNs
or numbers.  `spherefunv()` is the empty SPHEREFUNV.
"""
function spherefunv(@nospecialize(varargin...))
    # Return an empty SPHEREFUNV:
    if isempty(varargin)
        return SphereFunv()
    end

    # This is a SPHEREFUNV: return it.
    if varargin[1] isa SphereFunv
        return varargin[1]
    end

    # Check for the 'vectorize' flag:
    vectorize = false
    args = Any[]
    for a in varargin
        if _sa_streq(a, "vectorize")
            vectorize = true
        else
            push!(args, a)
        end
    end

    # Unpack cell arrays (Julia vectors/tuples of components):
    fh = Any[]
    for a in args
        if (a isa AbstractVector || a isa Tuple) && !(a isa AbstractVector{<:Number})
            append!(fh, collect(a))
        else
            push!(fh, a)
        end
    end

    # Convert each component to a SPHEREFUN:
    for jj in eachindex(fh)
        if fh[jj] isa Function
            if !vectorize
                fh[jj] = spherefun(fh[jj])
            else
                fh[jj] = spherefun(fh[jj], "vectorize")
            end
        elseif fh[jj] isa SphereFun
            # Nothing to do.
        elseif fh[jj] isa ChebFun || fh[jj] isa Union{Number,AbstractArray{<:Number}}
            fh[jj] = spherefun(fh[jj])
        end
    end

    # Stop now if there are too many components
    if length(fh) > 3
        cheb_error("CHEBFUN:SPHEREFUNV:spherefunv:arrayValued",
                   "More than three components is not supported.")
    end

    # Stop now if there are too few components:
    if length(fh) < 3
        cheb_error("CHEBFUN:SPHEREFUNV:spherefunv:arrayValued",
                   "Less than three components is not supported.")
    end

    # Check the domains of all the spherefuns are the same:
    pass = [domainCheck(fh[1], fh[jj]) for jj in 2:length(fh)]
    if !all(pass)
        cheb_error("SPHEREFUN:SPHEREFUNV:spherefunv:domainCheck",
                   "All spherefun objects need to have the same domain.")
    end

    # Assign to the SPHEREFUNV object:
    return SphereFunv(fh, false)
end

"""
    isempty(F::SphereFunv)

True for an empty SPHEREFUNV (port of @spherefunv/isempty.m).
"""
Base.isempty(F::SphereFunv) = isempty(F.components)
