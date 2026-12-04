# MStruct: a MATLAB-struct-like container (Dict-backed, property syntax).
#
#   s = MStruct(hscale = 1.0, vscale = 0.0)
#   s.hscale            # property access
#   s.vscale = 2.0      # property assignment (creates the field if missing)
#   isfield(s, :hscale) # true
#   rmfield(s, :hscale) # returns a copy without the field
#
# IMPORTANT (value semantics): MATLAB structs are copied on assignment, MStruct
# is a reference type.  Any function that modifies an MStruct passed in as an
# argument must first do `s = copy(s)`.  `copy` recursively copies nested
# MStructs (but not arrays stored in fields).

mutable struct MStruct
    __dict::Dict{Symbol,Any}
end


MStruct(pairs::Pair...) = MStruct(Dict{Symbol,Any}(Symbol(k) => v for (k, v) in pairs))
MStruct(; kw...) = MStruct(Dict{Symbol,Any}(kw))
MStruct(d::AbstractDict) = MStruct(Dict{Symbol,Any}(Symbol(k) => v for (k, v) in d))

_mdict(s::MStruct) = getfield(s, :__dict)

function Base.getproperty(s::MStruct, k::Symbol)
    d = _mdict(s)
    haskey(d, k) || throw(ChebfunError("MATLAB:nonExistentField",
                                       "Reference to non-existent field '$k'."))
    return d[k]
end
Base.setproperty!(s::MStruct, k::Symbol, v) = (_mdict(s)[k] = v; s)
Base.propertynames(s::MStruct) = Tuple(sort!(collect(keys(_mdict(s)))))
Base.hasproperty(s::MStruct, k::Symbol) = haskey(_mdict(s), k)

isfield(s::MStruct, k::Symbol) = haskey(_mdict(s), k)
isfield(s::MStruct, k::AbstractString) = haskey(_mdict(s), Symbol(k))
isfield(s::MStruct, ks::AbstractVector) = [isfield(s, k) for k in ks]
isfield(::Any, ::Any) = false

"""
    getfield_default(s, k, default)

Return `s.k` if the field exists and is not empty, otherwise `default`.
(Mirrors the common MATLAB idiom `if ~isfield(s,'k') || isempty(s.k) ...`.)
"""
function getfield_default(s::MStruct, k::Symbol, default)
    d = _mdict(s)
    if haskey(d, k)
        v = d[k]
        (v === nothing || (v isa AbstractArray && isempty(v)) ||
         (v isa AbstractString && isempty(v))) && return default
        return v
    end
    return default
end

function rmfield(s::MStruct, k)
    t = copy(s)
    delete!(_mdict(t), Symbol(k))
    return t
end

fieldnames_m(s::MStruct) = sort!(collect(keys(_mdict(s))))

function Base.copy(s::MStruct)
    d = Dict{Symbol,Any}()
    for (k, v) in _mdict(s)
        d[k] = v isa MStruct ? copy(v) : v
    end
    return MStruct(d)
end
Base.deepcopy_internal(s::MStruct, dict::IdDict) =
    MStruct(Base.deepcopy_internal(_mdict(s), dict))

Base.:(==)(a::MStruct, b::MStruct) = _mdict(a) == _mdict(b)
# isequal of MATLAB structs treats NaN == NaN (MATLAB isequaln), recursively.
Base.isequal(a::MStruct, b::MStruct) = isequal(_mdict(a), _mdict(b))
Base.isempty(s::MStruct) = isempty(_mdict(s))

function Base.show(io::IO, s::MStruct)
    print(io, "MStruct(")
    first = true
    for k in fieldnames_m(s)
        first || print(io, ", ")
        first = false
        print(io, k, " = ")
        show(io, _mdict(s)[k])
    end
    print(io, ")")
end

"""
    mergestructs(a, b)

Return a copy of `a` with the fields of `b` added/overwritten (recursively for
nested MStructs).  Mirrors `chebpref.mergePrefStructs`.
"""
function mergestructs(a::MStruct, b::MStruct)
    out = copy(a)
    for (k, v) in _mdict(b)
        if isfield(out, k) && (getproperty(out, k) isa MStruct) && (v isa MStruct)
            setproperty!(out, k, mergestructs(getproperty(out, k), v))
        else
            setproperty!(out, k, v isa MStruct ? copy(v) : v)
        end
    end
    return out
end
