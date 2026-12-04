# Port of @chebfun/feval.m.

"""
    feval(f, x)                 /  f(x)
    feval(f, x, "left")         /  f(x, "left")   (also "-", "right", "+")
    feval(f, "left")            (also "start", "-", "right", "end", "+")

Evaluate the ChebFun (or Quasimatrix) `f` at the points `x` (port of
@chebfun/feval.m).  `x` may be a number or an array of any size.  For an
array-valued column ChebFun with m columns, `feval(f, x)` for an r x c array
`x` is r x (c*m) (as in MATLAB); for a single column it has the shape of `x`.
A scalar `x` with a single column gives a number; a vector `x` gives a
vector.  For a row ChebFun (`f.isTransposed`) the result is transposed.

`feval(f, x, "left")` / `"right"` (or `"-"` / `"+"`) evaluate the left/right
limits at breakpoints.  `feval(f, "left")` / `feval(f, "right")` return the
values at the endpoints of the domain.  `feval(f, g)` for a ChebFun `g`
returns `compose(g, f)`.
"""
function feval(F::Union{ChebFun,Quasimatrix}, x, varargin...)
    out = _feval_raw(F, x, varargin...)
    (x isa ChebFun || x isa Quasimatrix) && return out
    if x isa AbstractString || x isa Symbol
        return _feval_output(out, 1.0)
    end
    return _feval_output(out, x)
end

# feval returning the MATLAB-shaped result (2-D arrays are matrices).
function _feval_raw(F::Union{ChebFun,Quasimatrix}, x, varargin...)
    if isempty(F)
        return Float64[]
    elseif x isa AbstractArray && isempty(x)
        # Return empty matrix with dimensions of the appropriate size.
        return zeros(size(x))
    end

    if x isa ChebFun || x isa Quasimatrix
        return compose(x, F)
    end

    F1 = F isa Quasimatrix ? F.columns[1] : F

    if x isa AbstractString || x isa Symbol
        pv = F isa Quasimatrix ? reduce(hcat, [Fk.pointValues for Fk in F.columns]) :
             F.pointValues
        if _chebfun_streq(x, ("left", "start", "-"))
            out = pv[1:1, :]
        elseif _chebfun_streq(x, ("right", "end", "+"))
            out = pv[end:end, :]
        else
            cheb_error("CHEBFUN:CHEBFUN:feval:strInput", "Unknown input argument \"$(x)\".")
        end
        if F1.isTransposed
            out = permutedims(out)
        end
        return out
    end

    if !(x isa Number || x isa AbstractArray{<:Number})
        cheb_error("CHEBFUN:CHEBFUN:subsref:nonnumeric",
                   "Cannot evaluate chebfun for non-numeric type.")
    end

    xa = x isa Number ? fill(x, 1, 1) : (x isa AbstractVector ? reshape(collect(x), :, 1) : collect(x))

    if F isa ChebFun
        out = _feval_columnFeval(F, xa, varargin...)
    else
        # Deal with quasimatrices:
        out = cat([_feval_columnFeval(Fk, xa, varargin...) for Fk in F.columns]...; dims = 2)
    end

    if F1.isTransposed
        # We got a passed a row CHEBFUN. If X had more than two dimensions, we
        # can't simply transpose the output from above, instead, we need to
        # use permute.
        ndimsx = ndims(xa)
        if ndimsx <= 2
            out = permutedims(out)
        else
            # We define "transposition" in this case to mean the switching of
            # the first two dimensions.
            out = permutedims(out, [2; 1; 3:ndimsx])
        end
    end

    return out
end

# Convert a MATLAB-shaped output to the Julia convention: a number for a 1x1
# result of a scalar input, a Vector for a column result of a scalar or
# vector input.
function _feval_output(out, x)
    if x isa Number && length(out) == 1
        return out[1]
    elseif (x isa Number || x isa AbstractVector) && ndims(out) == 2 && size(out, 2) == 1
        return vec(out)
    end
    return out
end

function _feval_columnFeval(f::ChebFun, x::AbstractArray, varargin...)
    # Reshape x to be a column vector:
    sizex = size(x)
    ndimsx = ndims(x)
    x = vec(x)

    numFuns = length(f.funs)

    # Un-transpose f if necessary so that we can be sure we always have a
    # column CHEBFUN:
    funs = f.funs
    dom = f.domain
    isTrans = f.isTransposed

    # We can only use the leftFlag and rightFlag at breakpoints.
    leftFlag = false
    rightFlag = false
    if length(varargin) > 0
        lr = varargin[1]
        leftFlag = _chebfun_streq(lr, ("left", "-"))
        rightFlag = _chebfun_streq(lr, ("right", "+"))
        if !(leftFlag || rightFlag)
            if lr isa AbstractString || lr isa Symbol
                cheb_error("CHEBFUN:CHEBFUN:feval:leftRightChar",
                           "Unknown input argument \"$(lr)\".")
            else
                cheb_error("CHEBFUN:CHEBFUN:feval:leftRight", "Unknown input argument.")
            end
        end
    end

    #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% EVALUATE %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if numFuns == 1

        # Things are simple when there is only a single FUN:
        out = _feval_mat(funs[1], x, varargin...)
        numCols = size(out, 2)

    else

        # For multiple FUNs we must determine which FUN corresponds to each x.

        # Initialise output matrix:
        numCols = numColumns(f)
        out = zeros(promote_type(eltype(x), Float64), length(x), numCols)

        # Replace the first and last domain entries with +/-inf. (Since we
        # want to use FUN{1} if real(x) < dom(1) and FUN{end} if real(x) >
        # dom(end)).
        domInf = [-Inf; dom[2:end-1]; Inf]

        # Loop over each FUN. If real(x) is in [dom(k) dom(k+1)] then use
        # FUN{k}.
        xReal = real.(x)
        for k in 1:numFuns
            I = (xReal .>= domInf[k]) .& (xReal .< domInf[k+1])
            if any(I)
                # Evaluate the appropriate fun:
                vk = _feval_mat(funs[k], x[I], varargin...)
                if eltype(vk) <: Complex && !(eltype(out) <: Complex)
                    out = complex(out)
                end
                out[I, :] = vk
            end
        end

    end

    #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% BREAKPOINTS %%%%%%%%%%%%%%%%%%%%%%%%%%%%
    # If the evaluation point corresponds to a breakpoint, we get the value from
    # f.pointValues. However, if the 'left' or 'right' flag is given, we
    # instead get the corresponding limit at the break.
    domIndices = [something(findfirst(==(xk), dom), 0) for xk in x]
    xAtBreaks = domIndices .> 0
    if any(xAtBreaks)
        if leftFlag
            # Note that for leftFlag we use 'rval-local', which corresponds to
            # the function value at the right part of the subdomain.
            rvals = reduce(vcat, [rowmat(rval(fk)) for fk in funs])
            pointValues = [f.pointValues[1:1, :]; rvals]
        elseif rightFlag
            # Similarly rightFlag uses lval-local.
            lvals = reduce(vcat, [rowmat(lval(fk)) for fk in funs])
            pointValues = [lvals; f.pointValues[end:end, :]]
        else
            pointValues = f.pointValues
        end
        # Set the output values for any values of x at the breakpoints.
        T = promote_type(eltype(out), eltype(pointValues))
        out = Matrix{T}(out)
        out[xAtBreaks, :] = pointValues[domIndices[xAtBreaks], :]
    end

    #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% RESHAPE %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    # Reshape fx, which is a column vector or horizontal concatenation of column
    # vectors, to be of the appropriate size, and handle transposition.
    sizefx = collect(sizex)
    sizefx[2] = numCols * sizex[2]
    if ndimsx == 2
        # If x was just a matrix or vector, the reshape is straightforward.
        out = reshape(out, sizefx...)
    else
        # If x had more than two dimensions, we have to be more careful.  The
        # permutation effects a transpose which keeps certain columnar blocks
        # of the fx matrix intact, putting the entries in the correct order
        # for reshape().
        blockLength = sizex[1] * sizex[2]
        blocksPerCol = prod(sizex[3:end])
        out = reshape(permutedims(reshape(out, blockLength, blocksPerCol, numCols), (1, 3, 2)),
                      sizefx...)
    end

    return out
end

# Evaluate a FUN at a vector of points; always returns a length(x) x m Matrix.
function _feval_mat(g, x::AbstractVector, varargin...)
    y = isempty(varargin) ? feval(g, x) : feval(g, x, varargin...)
    if y isa Number
        return fill(y, 1, 1)
    elseif y isa AbstractVector
        return reshape(y, :, 1)
    end
    return y
end

# Call syntax: f(x), f(x, "left"), f(x, k) (columns), f(:, k), f(g) (compose).
(f::ChebFun)(args...) = subsref(f, "()", args...)
(f::Quasimatrix)(args...) = subsref(f, "()", args...)
