# Port of @chebfun2v/chebfun2v.m (the CHEBFUN2V class constructor), the
# @separableApprox/vertcat.m method that builds CHEBFUN2V objects, and the
# basic CHEBFUN2V queries isempty and disp.

# Value semantics: copying a CHEBFUN2V also copies its vector of components.
Base.copy(F::ChebFun2v) = ChebFun2v(copy(F.components), F.nComponents, F.isTransposed)

"""
    chebfun2v(f, g)
    chebfun2v(f, g, h)
    chebfun2v(f, g, [a, b, c, d])
    chebfun2v(f, g, h, [a, b, c, d])
    chebfun2v([f, g, ...])           (MATLAB cell array {f, g, ...})
    chebfun2v(..., "vectorize")

Class constructor for CHEBFUN2V objects (port of @chebfun2v/chebfun2v.m): a
vector-valued function with two or three CHEBFUN2 components.  The
components may be functions, CHEBFUN2 objects or numbers (anything the
CHEBFUN2 constructor accepts).  `chebfun2v()` is the empty CHEBFUN2V.
"""
Base.@nospecializeinfer function chebfun2v(@nospecialize(varargin...))
    # Return an empty CHEBFUN2V:
    if isempty(varargin)
        return ChebFun2v()
    end

    # This function calls the CHEBFUN2 constructor once for each non-zero
    # component because a CHEBFUN2V is just vector of CHEBFUN2 objects.

    # If argument is a CHEBFUN2V, nothing to do:
    if varargin[1] isa ChebFun2v
        return varargin[1]
    end

    args = Any[varargin...]

    # Go and try find the domain:
    domain = [-1.0, 1.0, -1.0, 1.0]
    jj = 1
    while jj <= length(args)
        a = args[jj]
        if _sa_isnumericarg(a) && !(a isa Number) && length(a) == 4
            domain = Float64.(vec(collect(a)))
            deleteat!(args, jj)
            continue
        elseif a isa ChebFun2
            domain = a.domain
        end
        jj += 1
    end

    # Go pick up vectorize flag:
    vectorize = false
    jj = 1
    while jj <= length(args)
        if _sa_streq(args[jj], "vectorize")
            vectorize = true
            deleteat!(args, jj)
            continue
        end
        jj += 1
    end

    # Unwrap input arguments;
    fh = Any[]
    for a in args
        if (a isa AbstractVector || a isa Tuple) && !(a isa AbstractArray{<:Number})
            for b in a
                push!(fh, b)
            end
        else
            push!(fh, a)
        end
    end

    # Convert all function handles to chebfun2 objects:
    for jj in eachindex(fh)
        if fh[jj] isa Function || fh[jj] isa AbstractString
            if !vectorize
                fh[jj] = chebfun2(fh[jj], domain)
            else
                fh[jj] = chebfun2(fh[jj], domain, "vectorize")
            end
        elseif fh[jj] isa ChebFun2
            # (keep)
        elseif _sa_isnumericarg(fh[jj])
            fh[jj] = chebfun2(fh[jj], domain)
        end
    end

    # Stop now if there are too many components
    if length(fh) > 3
        cheb_error("CHEBFUN:CHEBFUN2V:chebfun2v:arrayValued",
                   "More than three components is not supported.")
    end

    # Stop now if there are no components:
    if length(fh) == 0
        cheb_error("CHEBFUN:CHEBFUN2V:chebfun2v:empty",
                   "The Chebfun2 constructor needs to be given function handles or chebfun2 objects.")
    end

    # Check the domains of all the chebfun2s are the same:
    pass = trues(length(fh) - 1)
    for jj in 2:length(fh)
        pass[jj-1] = domainCheck(fh[1], fh[jj])
    end

    if !all(pass)
        cheb_error("CHEBFUN:CHEBFUN2V:chebfun2v:domainCheck",
                   "All chebfun2 objects need to have the same domain.")
    end

    # Assign to the Chebfun2v object:
    return ChebFun2v(fh, length(fh), false)
end

"""
    vertcat(f, g)  /  [f; g]
    vertcat(f, g, h)
    vertcat(f, G::ChebFun2v)

Vertical concatenation of SEPARABLEAPPROX objects: returns a CHEBFUN2V
(port of @separableApprox/vertcat.m).  `vertcat(f)` returns f.
"""
function vertcat(f1::SeparableApprox, rest::Union{SeparableApprox,ChebFun2v,Number}...)
    varargin = (f1, rest...)
    nargin = length(varargin)
    if nargin == 1
        # VERTCAT of one argument just returns the same thing back to the user:
        return varargin[1]
    elseif nargin > 1
        if varargin[2] isa ChebFun2v
            f = varargin[1]
            F = varargin[2]
            if F.nComponents > 2
                cheb_error("CHEBFUN:SEPARABLEAPPROX:vertcat:tooManyComponents",
                           "Only CHEBFUN2V objects with 2 or 3 components are valid.")
            else
                Fc = F.components
                g = Fc[1]
                h = Fc[2]
                return chebfun2v(Any[f, g, h])
            end
        elseif varargin[2] isa SeparableApprox
            # call the CHEBFUN2V constructor.
            return chebfun2v(varargin...)
        end
    end
    cheb_error("CHEBFUN:SEPARABLEAPPROX:vertcat:tooManyInputs",
               "Cannot vertically concatenate more than three SEPARABLEAPPROX objects.")
end
Base.vcat(f::SeparableApprox, rest::Union{SeparableApprox,ChebFun2v,Number}...) = vertcat(f, rest...)

"""
    isempty(F::ChebFun2v)

True for an empty CHEBFUN2V (port of @chebfun2v/isempty.m).
"""
function Base.isempty(F::ChebFun2v)
    isempty(F.components) && return true
    return all(isempty, F.components)
end

"""
    show(io, F::ChebFun2v)

Display a CHEBFUN2V (port of @chebfun2v/disp.m and display.m).
"""
function Base.show(io::IO, F::ChebFun2v)
    if isempty(F)
        print(io, "empty chebfun2v")
        return
    end
    tString = F.isTransposed ? "Row vector" : "Column vector"
    println(io, "   chebfun2v object (", tString, ") containing:")
    for j in 1:F.nComponents
        show(io, F.components[j])
        j < F.nComponents && println(io)
    end
end
Base.show(io::IO, ::MIME"text/plain", F::ChebFun2v) = show(io, F)
