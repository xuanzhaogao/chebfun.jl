# Port of @chebfun/horzcat.m, vertcat.m and cat.m.

_cat_ischeb(v) = v isa ChebFun || v isa Quasimatrix
_cat_isTransposed(v::ChebFun) = v.isTransposed
_cat_isTransposed(v::Quasimatrix) = v.columns[1].isTransposed
_cat_isempty(v) = v === nothing || isempty(v)

"""
    horzcat(F1, F2, ...)      /  [F1 F2 ...]

Port of @chebfun/horzcat.m: horizontal concatenation of CHEBFUN objects (and
numbers, which are converted to constant CHEBFUNs on the domain of the first
CHEBFUN).  If all inputs have the same breakpoints and are smooth (no
singularities or delta functions, and all or none periodic) the result is an
array-valued ChebFun; otherwise a Quasimatrix.  For row CHEBFUN objects
`[F1 F2]` is `[F1.'; F2.'].'`.
"""
function _chebfun_horzcat(varargin...)
    varargin = Any[varargin...]

    # Remove empties:
    empties = [_cat_isempty(v) for v in varargin]
    if all(empties)
        return varargin[1]
    else
        varargin = varargin[.!empties]
    end

    # Return a single input:
    if length(varargin) == 1
        return varargin[1]
    end

    # Check that the transpose states are consistent:
    isCheb = [_cat_ischeb(v) for v in varargin]
    chebfun1 = varargin[findfirst(isCheb)]
    if !all(_cat_isTransposed(chebfun1) == _cat_isTransposed(v) for v in varargin[isCheb])
        cheb_error("CHEBFUN:CHEBFUN:horzcat:transpose",
                   "Dimensions of matrices being concatenated are not consistent. ")
    end

    # Horizontal concatenation of row CHEBFUN objects produces a CHEBMATRIX:
    if _cat_isTransposed(chebfun1)
        args = [transpose(v) for v in varargin]
        return adjoint(_chebfun_vertcat(args...))
    end

    # Promote doubles to CHEBFUN objects:
    domain1 = (chebfun1 isa Quasimatrix ? chebfun1.columns[1] : chebfun1).domain
    for k in findall(.!isCheb)
        varargin[k] = chebfun(varargin[k], domain1)
    end

    # Deal with quasimatrices:
    numElements = [v isa Quasimatrix ? length(v.columns) : 1 for v in varargin]
    if any(numElements .> 1)
        args = Any[]
        for k in eachindex(varargin)
            append!(args, varargin[k] isa Quasimatrix ? varargin[k].columns :
                          Any[varargin[k]])
        end
        return _chebfun_horzcat(args...)
    end
    varargin = ChebFun[v isa Quasimatrix ? v.columns[1] : v for v in varargin]

    # Check the domains:
    allDomainsCell = [v.domain for v in varargin]
    domainEnds = allDomainsCell[1][[1, end]]
    if any(d -> any(d[[1, end]] .!= domainEnds), allDomainsCell)
        cheb_error("CHEBFUN:CHEBFUN:horzcat:domains", "Inconsistent domains.")
    end

    # Check to see if the breakpoints of the inputs are the same:
    differentBreakpoints = false
    if any(Base.diff([length(d) for d in allDomainsCell]) .!= 0)
        differentBreakpoints = true
    else
        tol = maximum(hscale(v) * eps() for v in varargin)
        # (MATLAB: any(d - domain1) > tol, i.e., any difference at all.)
        if any(d -> (any(d .- domain1 .!= 0) > tol), allDomainsCell)
            differentBreakpoints = true
        end
    end

    # Check for singularities/delta functions/periodicity:
    isSingular = any(issing(v) for v in varargin)
    isDelta = any(isdelta(v) for v in varargin)
    isAllPeriodic = all(isPeriodicTech(v) for v in varargin)
    isQuasiPeriodic = any(isPeriodicTech(v) for v in varargin) && !isAllPeriodic

    if differentBreakpoints || isSingular || isDelta || isQuasiPeriodic  # (form a quasimatrix)
        isArrayCheb = [size(v, 2) > 1 for v in varargin]
        if any(isArrayCheb)
            args = ChebFun[]
            for k in eachindex(varargin)
                append!(args, num2cell(varargin[k]))
            end
        else
            args = ChebFun[varargin...]
        end
        return Quasimatrix(args)
    else # (form an array-valued CHEBFUN)
        out = copy(varargin[1])
        numInts = length(out.domain) - 1
        funs = copy(out.funs)
        for k in 1:numInts
            funs[k] = hcat([v.funs[k] for v in varargin]...)
        end
        out.funs = funs
        imps = [v.pointValues for v in varargin]
        out.pointValues = reduce(hcat, imps)
        return out
    end
end

"""
    vertcat(F1, F2, ...)      /  [F1; F2; ...]

Port of @chebfun/vertcat.m: vertical concatenation of row CHEBFUN objects
(gives an array-valued row ChebFun); for column CHEBFUN objects a CHEBMATRIX.
"""
function _chebfun_vertcat(varargin...)
    varargin = Any[varargin...]

    # Check that the transpose states are consistent:
    isCheb = [_cat_ischeb(v) for v in varargin]
    chebfun1 = varargin[findfirst(isCheb)]
    if !all(_cat_isTransposed(chebfun1) == _cat_isTransposed(v) for v in varargin[isCheb])
        cheb_error("CHEBFUN:CHEBFUN:vertcat:transpose",
                   "Dimensions of matrices being concatenated are not consistent. ")
    end

    numElements = [v isa AbstractArray ? length(v) : 1 for v in varargin]
    for k in findall(isCheb)
        # (min(size(u)) for a CHEBFUN u)
        v = varargin[k]
        numElements[k] = v isa Quasimatrix ? length(v.columns) : numColumns(v)
    end
    if any(numElements .> 1)
        for k in eachindex(varargin)
            varargin[k] = _chebfun_operator_factories[].chebmatrix(_cat_isCheb_num2cell(varargin[k]))
        end
        out = vcat(varargin...)
        cheb_warn("CHEBFUN:CHEBFUN:vertcat:join",
                  "Vertical concatenation of CHEBFUN objects now produces a CHEBMATRIX\n" *
                  "The V4 behaviour can be reproduced using the JOIN() method.")
        warning_off("CHEBFUN:CHEBFUN:vertcat:join")
        return out
    end

    if _cat_isTransposed(chebfun1)
        args = [transpose(v) for v in varargin]
        return adjoint(_chebfun_horzcat(args...))
    else
        return _chebfun_operator_factories[].chebmatrix(reshape(varargin, :, 1))
    end
end

_cat_isCheb_num2cell(v) = _cat_ischeb(v) ? num2cell(v) : v

"""
    cat(dim, F1, F2, ...)

Port of @chebfun/cat.m: `cat(1, ...)` is `vertcat`, `cat(2, ...)` is
`horzcat`.
"""
function _chebfun_cat(dim, varargin...)
    if dim isa ChebFun || dim isa Quasimatrix
        cheb_error("CHEBFUN:CHEBFUN:cat:dim",
                   "First input to CHEBFUN/CAT must be 1 or 2.\n\n" *
                   " )\\_/(    ChebMeow\n (o.o)\n (_|_)_/")
    elseif dim == 1
        return _chebfun_vertcat(varargin...)
    elseif dim == 2
        return _chebfun_horzcat(varargin...)
    else
        cheb_error("CHEBFUN:CHEBFUN:cat:invalidDim", "CHEBFUN dimension must be 1 or 2.")
    end
end
Base.cat(dim::Integer, f::Union{ChebFun,Quasimatrix}, varargin...) = _chebfun_cat(dim, f, varargin...)
Base.cat(dim::Integer, a, f::Union{ChebFun,Quasimatrix}, varargin...) = _chebfun_cat(dim, a, f, varargin...)
Base.cat(f::Union{ChebFun,Quasimatrix}, varargin...) = _chebfun_cat(f, varargin...)
# Disambiguation of the two methods above when both leading args are chebfuns.
Base.cat(dim::Integer, f::Union{ChebFun,Quasimatrix}, g::Union{ChebFun,Quasimatrix}, varargin...) =
    _chebfun_cat(dim, f, g, varargin...)

# Julia array syntax: [f g] -> hcat, [f; g] -> vcat.
const _CatArg = Union{Number,AbstractVecOrMat{<:Number}}
horzcat(f::Union{ChebFun,Quasimatrix}, args...) = _chebfun_horzcat(f, args...)
horzcat(a::_CatArg, f::Union{ChebFun,Quasimatrix}, args...) = _chebfun_horzcat(a, f, args...)
vertcat(f::Union{ChebFun,Quasimatrix}, args...) = _chebfun_vertcat(f, args...)
vertcat(a::_CatArg, f::Union{ChebFun,Quasimatrix}, args...) = _chebfun_vertcat(a, f, args...)
Base.hcat(f::Union{ChebFun,Quasimatrix}, args...) = _chebfun_horzcat(f, args...)
Base.hcat(a::_CatArg, f::Union{ChebFun,Quasimatrix}, args...) = _chebfun_horzcat(a, f, args...)
Base.vcat(f::Union{ChebFun,Quasimatrix}, args...) = _chebfun_vertcat(f, args...)
Base.vcat(a::_CatArg, f::Union{ChebFun,Quasimatrix}, args...) = _chebfun_vertcat(a, f, args...)
# [a b; c d] -> vertcat(horzcat(a, b), horzcat(c, d)), as MATLAB evaluates it.
function _chebfun_hvcat(rows::Tuple{Vararg{Int}}, xs...)
    k = 0
    rowcats = Any[]
    for nr in rows
        push!(rowcats, nr == 1 ? xs[k+1] : _chebfun_horzcat(xs[k+1:k+nr]...))
        k += nr
    end
    return length(rowcats) == 1 ? rowcats[1] : _chebfun_vertcat(rowcats...)
end
Base.hvcat(rows::Tuple{Vararg{Int}}, a::Union{ChebFun,Quasimatrix}, xs...) =
    _chebfun_hvcat(rows, a, xs...)
Base.hvcat(rows::Tuple{Vararg{Int}}, a::_CatArg, b::Union{ChebFun,Quasimatrix}, xs...) =
    _chebfun_hvcat(rows, a, b, xs...)
