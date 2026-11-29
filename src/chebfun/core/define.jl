# Port of @chebfun/define.m, defineInterval.m and definePoint.m.

"""
    define(f, s, v)

Port of @chebfun/define.m: deprecated; throws an error (use `definePoint` or
`defineInterval`).
"""
define(f::Union{ChebFun,Quasimatrix}, s, v) =
    cheb_error("CHEBFUN:CHEBFUN:define:deprecated",
               "CHEBFUN/DEFINE is deprecated. Use DEFINEPOINT or DEFINEINTERVAL.")

"""
    f = defineInterval(f, subInt, g)

Port of @chebfun/defineInterval.m: supply a new definition `g` (a CHEBFUN or
numeric data) for the CHEBFUN `f` on the interval `subInt = [a, b]` (MATLAB
`f{a, b} = g`).  The domain of `f` is extended if `subInt` lies outside it
(zero padding fills a gap).  If `g` is empty (`[]` or an empty CHEBFUN), the
interval is removed and the part of `f` to the right is shifted left.
"""
function defineInterval(f::Union{ChebFun,Quasimatrix}, subInt, g)
    subInt = Float64.(vec(collect(subInt)))

    # Check the domain:
    if any(Base.diff(subInt) .<= 0)
        cheb_error("CHEBFUN:CHEBFUN:defineInterval:invalidDomain", "Not a valid domain.")
    end

    numColsF = numColumns(f)

    # Make sure g is a CHEBFUN on the subinterval:
    if g === nothing || g isa Number || g isa AbstractArray
        gm = g === nothing ? zeros(0, 0) : (g isa Number ? fill(float(g), 1, 1) :
                                             (g isa AbstractVector ? reshape(collect(g), :, 1) : collect(g)))
        if size(gm, 2) == 1
            # Repeat the constant for each column of F.
            gm = repeat(gm, 1, numColsF)
        end
        if length(gm) == 0
            g = ChebFun()
        else
            g = chebfun(gm, subInt)
        end
    else
        g = restrict(g, subInt)
    end

    # Trivial case:
    if isempty(f)
        return g
    end

    # Check the dimensions of the inputs:
    numColsG = numColumns(g)
    if !isempty(g) && numColsG != numColsF
        cheb_error("CHEBFUN:CHEBFUN:defineInterval:numCols",
                   "Dimensions of matrices being concatenated are not consistent.")
    end

    if f isa ChebFun && g isa ChebFun
        # Array-valued CHEBFUN case:
        f = _defineInterval_columnsDefineInterval(f, subInt, g)
    else
        # Quasimatrix case:
        fc = cheb2cell(f)
        gc = isempty(g) ? [ChebFun() for k in eachindex(fc)] : cheb2cell(g)
        h = ChebFun[_defineInterval_columnsDefineInterval(fc[k], subInt, gc[k])
                    for k in eachindex(fc)]
        f = Quasimatrix(h)
    end
    return f
end

function _defineInterval_columnsDefineInterval(f::ChebFun, subInt, g::ChebFun)
    f = copy(f)
    if !isempty(g)                                      # Insert/overwrite
        if subInt[end] < f.domain[1]                    # Extension to the left
            padding = chebfun(0.0, [g.domain[end], f.domain[1]])
            f.domain = [g.domain; f.domain]
            f.funs = Fun[g.funs; padding.funs; f.funs]
            f.pointValues = [g.pointValues; f.pointValues]
        elseif subInt[1] > f.domain[end]                # Extension to the right
            padding = chebfun(0.0, [f.domain[end], g.domain[1]])
            f.domain = [f.domain; g.domain]
            f.funs = Fun[f.funs; padding.funs; g.funs]
            f.pointValues = [f.pointValues; g.pointValues]
        else                                            # SubInt intersects f.domain
            fLeft = restrict(f, [f.domain[1], subInt[1]])
            fRight = restrict(f, [subInt[end], f.domain[end]])
            f.funs = Fun[fLeft.funs; g.funs; fRight.funs]
            f.domain = [fLeft.domain[1:end-1]; g.domain; fRight.domain[2:end]]
            pvL = fLeft.pointValues
            pvR = fRight.pointValues
            # (MATLAB concatenates the [] of an empty restriction happily.)
            nc = size(g.pointValues, 2)
            isempty(pvL) && (pvL = zeros(eltype(g.pointValues), 0, nc))
            isempty(pvR) && (pvR = zeros(eltype(g.pointValues), 0, nc))
            f.pointValues = [pvL[1:end-1, :]; g.pointValues; pvR[2:end, :]]
        end
    else                                                # Remove
        if (subInt[2] < f.domain[1]) || (subInt[1] > f.domain[2])
            cheb_error("CHEBFUN:CHEBFUN:defineInterval:badremoveinterval",
                       "Interval to be removed is outside the domain.")
        else
            fLeft = restrict(f, [f.domain[1], subInt[1]])
            fRight = restrict(f, [subInt[end], f.domain[end]])
            if isempty(fRight)
                f = fLeft
            elseif isempty(fLeft)
                f = fRight
            else
                # Shift domain of fRight to close the gap:
                newEnds = fRight.domain .- fRight.domain[1] .+ fLeft.domain[end]
                rfuns = copy(fRight.funs)
                for j in eachindex(rfuns)
                    rfuns[j] = changeMap(rfuns[j], newEnds[j:j+1])
                end
                f.funs = Fun[fLeft.funs; rfuns]
                f.domain = [fLeft.domain[1:end-1]; newEnds]
                f.pointValues = [fLeft.pointValues[1:end-1, :]; fRight.pointValues]
            end
        end
    end
    return f
end

"""
    f = definePoint(f, s, v)

Port of @chebfun/definePoint.m: redefine the CHEBFUN `f` at the points `s`
to take the values `v` (MATLAB `f(s) = v`).  Breakpoints are introduced at
the points `s`.  For an array-valued `f`, `v` may be a scalar, a 1 x m row
(the same for all points) or a length(s) x m matrix.
"""
function definePoint(f::Union{ChebFun,Quasimatrix}, s, v)
    # Trivial case:
    if s === nothing || (s isa AbstractArray && isempty(s))
        return f
    end

    if f isa ChebFun
        # Array-valued case:
        return _definePoint_columnDefinePoint(f, s, v)
    else
        # Quasimatrix case:
        isTrans = f.columns[1].isTransposed
        vm = v isa Number ? fill(v, 1, 1) : (v isa AbstractVector ? reshape(v, :, 1) : v)
        if size(vm, 2 - isTrans) == 1
            vm = repeat(vm, 1, numColumns(f))
        end
        if isTrans
            vm = permutedims(vm)
        end
        cols = copy(f.columns)
        # (MATLAB: for k = numel(f), i.e., only the last column is redefined.)
        for k in length(cols):length(cols)
            cols[k] = _definePoint_columnDefinePoint(cols[k], s, vm[:, k])
        end
        return Quasimatrix(cols)
    end
end

function _definePoint_columnDefinePoint(f::ChebFun, s, v)
    # Make sure s is a column vector of points:
    s = s isa Number ? [Float64(s)] : Float64.(vec(collect(s)))

    if v === nothing || (v isa AbstractArray && isempty(v))
        cheb_error("CHEBFUN:CHEBFUN:definePoint:columnDefinePoint:conversion",
                   "Cannot assign empty values to points.")
    elseif !(v isa Number || v isa AbstractArray{<:Number})
        cheb_error("CHEBFUN:CHEBFUN:definePoint:columnDefinePoint:conversion",
                   "Conversion to numeric from $(typeof(v)) is not possible.")
    elseif (minimum(s) < f.domain[1]) || (maximum(s) > f.domain[end])
        cheb_error("CHEBFUN:CHEBFUN:definePoint:columnDefinePoint:outbounds",
                   "Cannot introduce points outside the domain.")
    end

    # Ensure v is a matrix of the correct size:
    numCols = numColumns(f)
    vm = v isa Number ? fill(v, 1, 1) : (v isa AbstractVector ? reshape(collect(v), :, 1) : collect(v))
    if length(vm) == 1
        vm = repeat(vm, length(s), numCols)
    elseif size(vm, 2) == numCols && size(vm, 1) == 1
        vm = repeat(vm, length(s), 1)
    elseif numCols == 1 && minimum(size(vm)) == 1 && length(vm) == length(s)
        vm = reshape(vm, :, 1)
    elseif (length(s) != size(vm, 1)) || (numCols != size(vm, 2))
        cheb_error("CHEBFUN:CHEBFUN:definePoint:columnDefinePoint:dimensions",
                   "Subscripted assignment dimension mismatch.")
    end

    # Restrict f to the domain with new breakpoints at s:
    sNew = munique([f.domain[1]; s; f.domain[end]])
    f = restrict(f, sNew)

    # Set the new values:
    mem = [x in f.domain for x in s]
    loc = [findfirst(==(x), f.domain) for x in s[mem]]
    pv = f.pointValues
    T = promote_type(eltype(pv), eltype(vm))
    pv = Matrix{T}(pv)
    pv[loc, :] = vm[mem, :]
    f = copy(f)
    f.pointValues = pv
    return f
end
