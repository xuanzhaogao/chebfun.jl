# Port of @blockCoeff: converts a LINBLOCK into a list of coefficients
# (CHEBFUNs) for the (descending) powers of the derivative in the operator.

"""
    blockCoeff(L::LinBlock[, pref])
    blockCoeff(coeffs, domain[, pref])
    blockCoeff(nothing)

Port of the BLOCKCOEFF constructor.  With a LINBLOCK, its stack is evaluated
with a dummy BLOCKCOEFF, giving the coefficients of the powers of the
derivative (`coeffs[1]` multiplies the highest derivative).  With data,
a BLOCKCOEFF with the coefficient(s) `coeffs` (a CHEBFUN or a vector of
CHEBFUNs) on `domain`.
"""
function blockCoeff(varargin...)
    arg = varargin[1]
    if arg === nothing || (arg isa AbstractArray && isempty(arg))
        pref = cheboppref()
        return BlockCoeff(Any[], Float64.(pref.domain), chebfunpref())
    elseif arg isa LinBlock
        L = arg
        dummy = blockCoeff(nothing)
        dummy.domain = L.domain
        if length(varargin) == 2
            dummy.pref = varargin[2]
        end
        return L.stack(dummy)
    else
        f = arg
        if !(f isa AbstractVector && !(f isa AbstractVector{<:Number}))
            f = Any[f]
        end
        A = BlockCoeff(Any[f...], Float64.(collect(varargin[2])), chebfunpref())
        if length(varargin) == 3
            A.pref = varargin[3]
        end
        return A
    end
end

Base.copy(A::BlockCoeff) = BlockCoeff(copy(A.coeffs), A.domain, A.pref)

# ------------------------------------------------------- basic constructors --
"""Port of blockCoeff/eye."""
eye(A::BlockCoeff) = blockCoeff(chebfun(1, A.domain, A.pref), A.domain)

"""Port of blockCoeff/zeros."""
Base.zeros(A::BlockCoeff) = blockCoeff(chebfun(0, A.domain, A.pref), A.domain)

"""Port of blockCoeff/mult."""
mult(A::BlockCoeff, f) = blockCoeff(f, A.domain)

Base.cumsum(A::BlockCoeff, m) =
    cheb_error("CHEBFUN:BLOCKCOEFF:cumsum:notSupported",
               "Conversion of integration to coefficients is not supported.")

"""Port of blockCoeff/diff: differentiate the operator `order` times."""
function Base.diff(A::BlockCoeff, order = 1)
    if !isempty(A.coeffs)
        # This syntax is used by the mtimes method to differentiate an
        # existing operator.
        D = A
    else
        # Initialize with an identity.
        D = eye(A)
    end
    # Differentiate the requested number of times.
    c = copy(D.coeffs)
    for d in 1:order
        m = length(c)
        c = c[[1; 1:m]]
        for k in 2:m
            c[k] = plus(diff(c[k]), c[k+1])
        end
        c[m+1] = diff(c[m+1])
    end
    return blockCoeff(c, A.domain)
end

Base.sum(A::BlockCoeff) =
    cheb_error("CHEBFUN:BLOCKCOEFF:sum:notSupported",
               "Conversion of integration to coefficients is not supported.")
feval(A::BlockCoeff, location, direction) =
    cheb_error("CHEBFUN:BLOCKCOEFF:feval:notSupported",
               "Conversion of evaluation to coefficients is not supported.")
inner(A::BlockCoeff, f) =
    cheb_error("CHEBFUN:BLOCKCOEFF:inner:notSupported",
               "Conversion of inner product to coefficients is not supported.")
Base.zero(A::BlockCoeff) =
    cheb_error("CHEBFUN:BLOCKCOEFF:feval:notSupported",
               "Conversion of evaluation to coefficients is not supported.")
fred(kernel, A::BlockCoeff, varargin...) =
    cheb_error("CHEBFUN:BLOCKCOEFF:cumsum:notSupported",
               "Conversion of integration to coefficients is not supported.")
volt(kernel, A::BlockCoeff, varargin...) =
    cheb_error("CHEBFUN:BLOCKCOEFF:cumsum:notSupported",
               "Conversion of integration to coefficients is not supported.")

# ----------------------------------------------------------- class methods --
"""Port of blockCoeff/mtimes: composition of the coefficient forms."""
mtimes(A::BlockCoeff, B::Union{Number,BlockCoeff}) = _blockCoeff_mtimes(A, B)
mtimes(A::Number, B::BlockCoeff) = _blockCoeff_mtimes(A, B)
function _blockCoeff_mtimes(A, B)
    if A isa Number
        # Allow multiplying a BLOCKCOEFF with a scalar.
        c = copy(B.coeffs)
        for k in eachindex(B.coeffs)
            c[k] = mtimes(A, c[k])
        end
        return blockCoeff(c, B.domain)
    elseif B isa Number
        return _blockCoeff_mtimes(B, A)
    end

    if isempty(A.coeffs) || isempty(B.coeffs)
        return blockCoeff(nothing)
    end

    # Initialize constant term of A times the coeffs of B.
    c = copy(B.coeffs)
    for k in eachindex(B.coeffs)
        c[k] = times(A.coeffs[end], c[k])
    end

    # Do a convolution-style multiplication for the rest of A.
    z = nothing
    if length(A.coeffs) > 1
        z = Any[mtimes(0, c[1])]  # an appropriate zero chebfun
    end
    for j in 1:length(A.coeffs)-1
        B = diff(B)  # differentiate this operator
        c = [z; c]
        for k in eachindex(B.coeffs)
            c[k] = plus(c[k], times(A.coeffs[end-j], B.coeffs[k]))
        end
    end

    return blockCoeff(c, A.domain)
end
Base.:*(A::Union{Number,BlockCoeff}, B::BlockCoeff) = mtimes(A, B)
Base.:*(A::BlockCoeff, B::Number) = mtimes(A, B)

"""Port of blockCoeff/plus."""
function plus(A::BlockCoeff, B::BlockCoeff)
    sA = length(A.coeffs)
    sB = length(B.coeffs)
    # Empty operand returns empty result.
    if sA == 0 || sB == 0
        return blockCoeff(nothing)
    end
    Ac = A.coeffs
    Bc = B.coeffs
    # Get to same length.
    if sA < sB
        z = mtimes(0, Ac[1])
        Ac = [Any[z for _ in 1:sB-sA]; Ac]
        sA = sB
    elseif sB < sA
        z = mtimes(0, Bc[1])
        Bc = [Any[z for _ in 1:sA-sB]; Bc]
    end
    # Do the work.
    c = Vector{Any}(undef, sA)
    for k in 1:sA
        c[k] = plus(Ac[k], Bc[k])
    end
    return blockCoeff(c, A.domain)
end
Base.:+(A::BlockCoeff, B::BlockCoeff) = plus(A, B)

"""Port of blockCoeff/uminus."""
function uminus(A::BlockCoeff)
    A = copy(A)
    A.coeffs = Any[uminus(c) for c in A.coeffs]
    return A
end
Base.:-(A::BlockCoeff) = uminus(A)
uplus(A::BlockCoeff) = A
