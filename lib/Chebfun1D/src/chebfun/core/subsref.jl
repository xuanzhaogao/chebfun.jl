# Port of @chebfun/subsref.m, subsasgn.m and end.m.
#
# MATLAB indexing syntax -> Julia:
#   f(x), f(x, 'left'), f(x, k), f(:, k), f(g)  ->  f(x), f(x, "left"), f(x, k),
#                                                  f(:, k), f(g)   (call syntax)
#                                                  or f[x], f[x, k], f[:, k]
#                                                  (getindex; supports `end`)
#   f(end), f(end, 2), f(:, end)                ->  f[end], f[end, 2], f[:, end]
#   f.prop                                      ->  f.prop  (fields, or get(f, "prop"))
#   f{a, b, ...}                                ->  subsref(f, "{}", a, b, ...)
#   f(x) = v,  f(:, k) = g                      ->  f[x] = v,  f[:, k] = g
#   f{a, b} = g                                 ->  subsasgn(f, "{}", (a, b), g)
#                                                  (or defineInterval(f, [a, b], g))
# The general MATLAB forms subsref(f, S) / subsasgn(f, S, v) with S an MStruct
# (fields `type`, `subs`) or a vector of them are also available.

_subsref_iscolon(x) = x isa Colon || (x isa AbstractString && x == ":") || x === :(:)

"""
    subsref(f, index)
    subsref(f, type, subs...)

Port of @chebfun/subsref.m.  `index` is an MStruct with fields `type` ("()",
".", "{}") and `subs` (a vector of subscripts, or a property name for "."), or
a vector of such structs; `subsref(f, "()", x, k)` is shorthand for one level.

* `"()"`: `f(x)` evaluates `f` at `x` (see `feval`); `f(x, "left")` /
  `"right"` / `"-"` / `"+"` evaluate left/right limits; `f(x, k)` evaluates
  columns `k` only; `f(:, k)` extracts columns; `f(g)` for a ChebFun `g` is
  `compose(g, f)`.
* `"."`: `get(f, prop)`.
* `"{}"`: `f{a, b}` restricts `f` to [a, b] (and simplifies).
"""
function subsref(f::Union{ChebFun,Quasimatrix}, index::MStruct)
    return subsref(f, [index])
end

function subsref(f::Union{ChebFun,Quasimatrix}, index::AbstractVector)
    isempty(index) && return f
    idx = index[1].subs
    typ = index[1].type
    idx = typ == "." ? idx : _subsref_subs(idx)
    out = _subsref_one(f, typ, idx)
    if length(index) > 1
        out = _subsref_chain(out, index[2:end])
    end
    return out
end

subsref(f::Union{ChebFun,Quasimatrix}, typ::AbstractString, subs...) =
    _subsref_one(f, typ, typ == "." ? subs[1] : Any[subs...])

_subsref_subs(s::AbstractArray) = s
_subsref_subs(s::Tuple) = Any[s...]
_subsref_subs(s) = s === nothing ? Any[] : Any[s]

# Continue a subscript chain on a non-chebfun output (numeric data, structs).
function _subsref_chain(out, index)
    for ind in index
        if out isa Union{ChebFun,Quasimatrix}
            return subsref(out, index)
        end
        if ind.type == "."
            out = getproperty(out, Symbol(ind.subs))
        elseif ind.type == "()"
            out = getindex(out, _subsref_subs(ind.subs)...)
        else
            cheb_error("CHEBFUN:CHEBFUN:subsref:unexpectedType",
                       "??? Unexpected index.type of $(ind.type)")
        end
    end
    return out
end

function _subsref_one(f, typ::AbstractString, idx)
    if typ == "()"

        # FEVAL / COMPOSE / extract columns:
        idx = Any[idx...]

        # Where to evaluate:
        isTransposed = (f isa Quasimatrix ? f.columns[1] : f).isTransposed
        if isTransposed
            f = transpose(f)
            if length(idx) > 1
                idx[1:2] = idx[[2, 1]]
            end
        end
        x = idx[1]

        numCols = numColumns(f)
        columnIndex = collect(1:numCols)  # Column index for array-valued CHEBFUNs.
        varIn = Any[]                     # Additional arguments.

        if length(idx) == 2 && _chebfun_streq(idx[2], ("left", "right", "-", "+"))
            # Left / right values:
            varIn = Any[idx[2]]
        elseif length(idx) == 2
            # Indexing in second dimension:
            i2 = idx[2]
            if _subsref_iscolon(i2)
                # Do nothing.
            elseif !(i2 isa AbstractString || i2 isa Symbol) && !isempty(i2) &&
                   maximum(i2) <= numCols
                # Column index of array-valued CHEBFUN:
                if i2 isa AbstractMatrix && size(i2, 1) > 1 && size(i2, 2) > 1
                    cheb_error("CHEBFUN:CHEBFUN:subsref:colidx",
                               "Column index must be a vector of integers.")
                end
                columnIndex = i2 isa Number ? [Int(i2)] : Int.(vec(collect(i2)))
            elseif !(i2 isa AbstractString || i2 isa Symbol) && !isempty(i2) &&
                   maximum(i2) > numCols
                cheb_error("CHEBFUN:CHEBFUN:subsref:badsubscript",
                           "Index exceeds CHEBFUN dimensions.")
            elseif !(i2 isa AbstractString || i2 isa Symbol) && isempty(i2)
                columnIndex = Int[]
            end
        elseif length(idx) > 1
            cheb_error("CHEBFUN:CHEBFUN:subsref:dimensions",
                       "Index exceeds CHEBFUN dimensions.")
        end

        # Compute the output:
        if x isa Number || (x isa AbstractArray && eltype(x) <: Number)
            # Call FEVAL():
            out = _feval_raw(f, x, varIn...)
            # Figure out which columns of the output we need to keep.
            xs = x isa Number ? (1, 1) : (x isa AbstractVector ? (length(x), 1) : size(x))
            evalPointCols = xs[2]
            outCols = ((columnIndex .- 1) .* evalPointCols .+ 1)' .+ (0:evalPointCols-1)
            nd = ndims(out)
            out = nd <= 2 ? out[:, vec(outCols)] :
                  out[:, vec(outCols), ntuple(_ -> Colon(), nd - 2)...]
        elseif x isa ChebFun || x isa Quasimatrix || _subsref_iscomposable(x)
            # Call COMPOSE():
            out = compose(x, f)
        elseif _subsref_iscolon(x)
            # Extract columns:
            if length(columnIndex) == numCols && columnIndex == collect(1:numCols)
                out = f
            else
                out = extractColumns(f, columnIndex)
            end
        else
            # Don't know what to do! Throw an error:
            cheb_error("CHEBFUN:CHEBFUN:subsref:nonnumeric",
                       "Cannot evaluate chebfun for non-numeric type.")
        end

        # Deal with row CHEBFUN objects:
        if isTransposed
            if out isa Union{ChebFun,Quasimatrix}
                out = transpose(out)
            else
                out = permutedims(out, [2; 1; 3:ndims(out)])
            end
        end

        if out isa AbstractArray
            out = _feval_output(out, x)
        end
        return out

    elseif typ == "."

        # Call GET() for .PROP access.
        return get(f, idx)

    elseif typ == "{}"

        # RESTRICT:
        idx = idx isa AbstractArray ? idx : Any[idx]
        if length(idx) == 1
            if _subsref_iscolon(idx[1])
                return f
            else
                cheb_error("CHEBFUN:CHEBFUN:subsref:badDomain", "Invalid domain syntax.")
            end
        elseif ndims(idx) == 1 || size(idx, 1) == 1
            x = reduce(vcat, [Float64.(vec(collect(a))) for a in idx])
            out = restrict(f, x)
            # Simplify the result:
            return simplify(out)
        else
            cheb_error("CHEBFUN:CHEBFUN:subsref:dimensions",
                       "Index exceeds chebfun dimensions.")
        end

    else

        # Unexpected type:
        cheb_error("CHEBFUN:CHEBFUN:subsref:unexpectedType",
                   "??? Unexpected index.type of $(typ)")

    end
end

# Objects other than chebfuns that a chebfun can be composed with (chebfun2,
# chebfun3, diskfun, spherefun, ...): their components define a method.
_subsref_iscomposable(x) = false

# f[...] is the same as f(...), and supports `end`.
Base.getindex(f::Union{ChebFun,Quasimatrix}, args...) = subsref(f, "()", args...)

"""
    lastindex(f)       # MATLAB f(end): the right end of the domain
    lastindex(f, k)    # f(end, :) / f(:, end)

Port of @chebfun/end.m.
"""
Base.lastindex(f::Union{ChebFun,Quasimatrix}) = _chebfun_end(f, 1, 1)
Base.lastindex(f::Union{ChebFun,Quasimatrix}, k::Integer) = _chebfun_end(f, k, 2)

function _chebfun_end(f, k, n)
    if n > 2 || k > 2
        cheb_error("CHEBFUN:CHEBFUN:end:ngt2", "Index exceeds CHEBFUN dimensions.")
    end
    f1 = f isa Quasimatrix ? f.columns[1] : f
    if ((k == 2) && !f1.isTransposed) || ((k == 1) && f1.isTransposed && (n > 1))
        # 'end' of the columns of a column chebfun (or rows of a row chebfun):
        return isempty(f) ? 0 : numColumns(f)
    else
        # 'end' of the domain:
        return f1.domain[end]
    end
end

"""
    subsasgn(f, index, val)
    subsasgn(f, type, subs, val)

Port of @chebfun/subsasgn.m.  `"()"`: `f(x) = v` redefines `f` at the points
`x` (`definePoint`); `f(:, k) = g` assigns columns (`assignColumns`).  `"{}"`:
`f{a, b} = g` redefines `f` on [a, b] (`defineInterval`).  `"."`: sets a
field.  In Julia, `f[x] = v` and `f[:, k] = g` work in place (`setindex!`).
"""
function subsasgn(f::Union{ChebFun,Quasimatrix}, index::MStruct, val)
    return subsasgn(f, index.type, index.subs, val)
end
subsasgn(f::Union{ChebFun,Quasimatrix}, index::AbstractVector, val) =
    subsasgn(f, index[1], val)

function subsasgn(f::Union{ChebFun,Quasimatrix}, typ::AbstractString, idx, val)
    if typ == "."
        # Call the built-in SUBSASGN:
        f = copy(f)
        setproperty!(f, Symbol(idx), val)
        return f
    elseif typ == "()"
        # Define a CHEBFUN at a point or set of points.
        idx = Any[_subsref_subs(idx)...]
        isTrans = (f isa Quasimatrix ? f.columns[1] : f).isTransposed
        if isTrans && length(idx) >= 2
            idx[1:2] = idx[[2, 1]]
        end
        if _subsref_iscolon(idx[1])
            return assignColumns(f, idx[2], val)
        else
            return definePoint(f, idx[1], val)
        end
    elseif typ == "{}"
        # Define a CHEBFUN on an interval.
        idx = _subsref_subs(idx)
        return defineInterval(f, reduce(vcat, [Float64.(vec(collect(a))) for a in idx]), val)
    else
        cheb_error("CHEBFUN:CHEBFUN:subsasgn:UnexpectedType",
                   "??? Unexpected index.type of $(typ)")
    end
end

# f[x] = v, f[:, k] = g (in place: the ChebFun object is updated).
function Base.setindex!(f::ChebFun, val, args...)
    g = subsasgn(f, "()", Any[args...], val)
    g isa ChebFun || cheb_error("CHEBFUN:CHEBFUN:subsasgn:quasi",
                                "Assignment would change the type of the CHEBFUN object.")
    for k in fieldnames(ChebFun)
        setfield!(f, k, getfield(g, k))
    end
    return f
end
function Base.setindex!(F::Quasimatrix, val, args...)
    G = subsasgn(F, "()", Any[args...], val)
    G isa Quasimatrix || cheb_error("CHEBFUN:CHEBFUN:subsasgn:quasi",
                                    "Assignment would change the type of the CHEBFUN object.")
    F.columns = G.columns
    return F
end

# MATLAB property access f.prop: fields, or any property known to get().
function Base.getproperty(f::ChebFun, s::Symbol)
    if s === :domain || s === :funs || s === :pointValues || s === :isTransposed
        return getfield(f, s)
    end
    return get(f, String(s))
end
Base.propertynames(f::ChebFun, private::Bool = false) = fieldnames(ChebFun)
