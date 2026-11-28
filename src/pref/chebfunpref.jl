# ChebfunPref: port of @chebfunpref / @chebpref.
#
# A ChebfunPref wraps an MStruct `prefList` with the MATLAB field layout:
#   domain, splitting, splitPrefs.{splitLength,splitMaxLength}, blowup,
#   blowupPrefs.{exponentTol,maxPoleOrder,defaultSingType},
#   enableDeltaFunctions, deltaPrefs.{deltaTol,proximityTol}, enableFunqui,
#   tech (a Julia type, e.g. ChebTech2), techPrefs (MStruct),
#   cheb2Prefs.{chebfun2eps,maxRank,sampleTest},
#   cheb3Prefs.{constructor,chebfun3eps,maxRank,sampleTest}
#
# Property access mirrors MATLAB's subsref: `p.splitting` reads prefList;
# unknown names (e.g. `p.chebfuneps`, `p.maxLength`) are looked up in the
# tech preferences merged with the tech's defaults (`techPref(p.tech)`).
# Assignment of unknown names goes into `techPrefs`.
#
#   p = chebfunpref()                   # copy of current defaults
#   p = chebfunpref(MStruct(splitting=true))
#   p = chebfunpref(p, q)               # merge
#   chebfunpref_setDefaults(:splitting, true)
#   chebfunpref_setDefaults([:splitPrefs, :splitLength], 200)
#   chebfunpref_setDefaults("factory")

mutable struct ChebfunPref
    prefList::MStruct
end

function chebfunpref_factoryDefaultPrefs()
    p = MStruct()
    p.domain = [-1.0, 1.0]
    p.splitting = false
    p.splitPrefs = MStruct(splitLength = 160, splitMaxLength = 6000)
    p.blowup = false
    p.blowupPrefs = MStruct(exponentTol = 1.1 * 1e-11, maxPoleOrder = 20,
                            defaultSingType = "sing")
    p.enableDeltaFunctions = true
    p.deltaPrefs = MStruct(deltaTol = 1e-9, proximityTol = 1e-11)
    p.enableFunqui = false
    p.tech = ChebTech2
    p.techPrefs = MStruct()
    p.cheb2Prefs = MStruct(chebfun2eps = eps(), maxRank = 513, sampleTest = true)
    p.cheb3Prefs = MStruct(constructor = "chebfun3f", chebfun3eps = eps(),
                           maxRank = 128, sampleTest = true)
    return p
end

const _CHEBFUNPREF_DEFAULTS = Ref{Union{Nothing,MStruct}}(nothing)

function _chebfunpref_defaults()
    if _CHEBFUNPREF_DEFAULTS[] === nothing
        _CHEBFUNPREF_DEFAULTS[] = chebfunpref_factoryDefaultPrefs()
    end
    return _CHEBFUNPREF_DEFAULTS[]::MStruct
end

_prefList(p::ChebfunPref) = getfield(p, :prefList)

"""
    chebfunpref()
    chebfunpref(s::MStruct)            # override fields given in s
    chebfunpref(p::ChebfunPref)        # returns a copy
    chebfunpref(p::ChebfunPref, q)     # q (ChebfunPref or MStruct) merged into p
    chebfunpref(; kw...)               # keyword overrides, e.g. splitting=true

Construct a preference object (port of the MATLAB `chebfunpref` constructor).
"""
function chebfunpref(inPrefList::MStruct = MStruct(); kw...)
    outList = copy(_chebfunpref_defaults())
    _chebfunpref_merge_into!(outList, inPrefList)
    if !isempty(kw)
        _chebfunpref_merge_into!(outList, MStruct(; kw...))
    end
    return ChebfunPref(outList)
end
chebfunpref(p::ChebfunPref) = ChebfunPref(copy(_prefList(p)))
chebfunpref(::Nothing) = chebfunpref()
function chebfunpref(p::ChebfunPref, q::ChebfunPref)
    inList = copy(_prefList(q))
    inList.techPrefs = mergestructs(techPref(inList.tech), inList.techPrefs)
    outList = copy(_prefList(p))
    _chebfunpref_merge_into!(outList, inList)
    return ChebfunPref(outList)
end
function chebfunpref(p::ChebfunPref, q::MStruct)
    outList = copy(_prefList(p))
    _chebfunpref_merge_into!(outList, q)
    return ChebfunPref(outList)
end

function _chebfunpref_merge_into!(outList::MStruct, inList::MStruct)
    for k in fieldnames_m(inList)
        v = getproperty(inList, k)
        if isfield(outList, k)
            cur = getproperty(outList, k)
            if cur isa MStruct && v isa MStruct
                setproperty!(outList, k, mergestructs(cur, v))
            else
                setproperty!(outList, k, v isa MStruct ? copy(v) : v)
            end
        else
            # Unknown top-level names are tech preferences.
            tp = outList.techPrefs
            setproperty!(tp, k, v)
        end
    end
    return outList
end

function Base.getproperty(p::ChebfunPref, k::Symbol)
    k === :prefList && return _prefList(p)
    pl = _prefList(p)
    if isfield(pl, k)
        if k === :techPrefs
            # A proxy: reads see the full (merged with tech defaults) tech
            # preferences, writes go to the stored techPrefs.  So both
            # `pref.techPrefs.maxLength` and `pref.techPrefs.maxLength = n`
            # behave as in MATLAB.
            return TechPrefsProxy(p)
        end
        return getproperty(pl, k)
    end
    full = techPref(pl.tech, pl.techPrefs)
    isfield(full, k) && return getproperty(full, k)
    # Tech preferences not known to this tech (e.g. trigtech-only prefs).
    isfield(pl.techPrefs, k) && return getproperty(pl.techPrefs, k)
    throw(ChebfunError("CHEBFUN:CHEBFUNPREF:subsref:badField",
                       "Unknown preference '$k'."))
end

"""
    TechPrefsProxy

Returned by `pref.techPrefs`.  Reading a field gives the merged value
(stored techPrefs over the tech defaults); assigning a field stores it in
`pref.prefList.techPrefs`.  Convert to a plain MStruct with `MStruct(proxy)`.
"""
struct TechPrefsProxy
    pref::ChebfunPref
end
_proxyfull(t::TechPrefsProxy) = (pl = _prefList(getfield(t, :pref)); techPref(pl.tech, pl.techPrefs))
function Base.getproperty(t::TechPrefsProxy, k::Symbol)
    full = _proxyfull(t)
    isfield(full, k) && return getproperty(full, k)
    throw(ChebfunError("CHEBFUN:CHEBFUNPREF:subsref:badField", "Unknown tech preference '$k'."))
end
Base.setproperty!(t::TechPrefsProxy, k::Symbol, v) =
    (setproperty!(_prefList(getfield(t, :pref)).techPrefs, k, v); t)
MStruct(t::TechPrefsProxy) = _proxyfull(t)
isfield(t::TechPrefsProxy, k::Symbol) = isfield(_proxyfull(t), k)
Base.propertynames(t::TechPrefsProxy) = propertynames(_proxyfull(t))
# (As MATLAB's chebfunpref.mergeTechPrefs: the pref's own tech defaults merged
# with its techPrefs are merged onto the defaults of T.)
techPref(T::Type, t::TechPrefsProxy) = techPref(T, getfield(t, :pref))
techPref(T::Type, p::ChebfunPref) = mergestructs(techPref(T), techPref(_prefList(p).tech, _prefList(p).techPrefs))

function Base.setproperty!(p::ChebfunPref, k::Symbol, v)
    pl = _prefList(p)
    if k === :prefList
        setfield!(p, :prefList, v)
    elseif isfield(pl, k)
        setproperty!(pl, k, v)
    else
        setproperty!(pl.techPrefs, k, v)
    end
    return p
end

Base.hasproperty(p::ChebfunPref, k::Symbol) =
    isfield(_prefList(p), k) || isfield(techPref(_prefList(p).tech, _prefList(p).techPrefs), k)
Base.copy(p::ChebfunPref) = ChebfunPref(copy(_prefList(p)))
isfield(p::ChebfunPref, k::Symbol) = hasproperty(p, k)

"""
    chebfunpref_setDefaults(name, value, name2, value2, ...)
    chebfunpref_setDefaults([:outer, :inner], value)
    chebfunpref_setDefaults("factory")
    chebfunpref_setDefaults(p::ChebfunPref)

Port of `chebfunpref.setDefaults`.
"""
function chebfunpref_setDefaults(args...)
    if length(args) == 1 && (args[1] == "factory" || args[1] == :factory)
        _CHEBFUNPREF_DEFAULTS[] = chebfunpref_factoryDefaultPrefs()
        return nothing
    end
    if length(args) == 1 && args[1] isa ChebfunPref
        _CHEBFUNPREF_DEFAULTS[] = copy(_prefList(args[1]))
        return nothing
    end
    if length(args) == 1 && args[1] isa MStruct
        _CHEBFUNPREF_DEFAULTS[] = _prefList(chebfunpref(args[1]))
        return nothing
    end
    defaults = _chebfunpref_defaults()
    factory = chebfunpref_factoryDefaultPrefs()
    isodd(length(args)) && cheb_error("CHEBFUN:CHEBFUNPREF:setDefaults:badArgs",
                                      "Name/value pairs required.")
    for i in 1:2:length(args)
        name, val = args[i], args[i+1]
        wantFactory = (val == "factory" || val == :factory)
        if name isa AbstractVector
            n1, n2 = Symbol(name[1]), Symbol(name[2])
            sub = getproperty(defaults, n1)
            setproperty!(sub, n2, wantFactory ? getproperty(getproperty(factory, n1), n2) : val)
        else
            name = Symbol(name)
            if isfield(defaults, name)
                setproperty!(defaults, name, wantFactory ? getproperty(factory, name) : val)
            else
                if wantFactory
                    defaults.techPrefs = rmfield(defaults.techPrefs, name)
                else
                    setproperty!(defaults.techPrefs, name, val)
                end
            end
        end
    end
    return nothing
end

"""Factory-default preferences (port of `chebfunpref.getFactoryDefaults`)."""
function chebfunpref_getFactoryDefaults()
    fd = chebfunpref_factoryDefaultPrefs()
    return ChebfunPref(fd)
end

"""
    chebfunpref_mergeTechPrefs(p1, p2)

Port of `chebfunpref.mergeTechPrefs`: returns an MStruct of tech preferences.
"""
function chebfunpref_mergeTechPrefs(p1, p2)
    a = p1 isa ChebfunPref ? techPref(_prefList(p1).tech, _prefList(p1).techPrefs) : p1
    b = p2 isa ChebfunPref ? techPref(_prefList(p2).tech, _prefList(p2).techPrefs) : p2
    return mergestructs(a, b)
end

"""
    techPref(Tech)          -> default tech preferences (MStruct)
    techPref(Tech, s)       -> defaults merged with s

Each tech (ChebTech1/2, TrigTech, ...) defines `techPref(::Type{<:Tech})`.
"""
techPref(T::Type, s::MStruct) = mergestructs(techPref(T), s)

function Base.show(io::IO, p::ChebfunPref)
    pl = _prefList(p)
    println(io, "chebfunpref object with the following preferences:")
    println(io, "    domain:                   [", pl.domain[1], ", ", pl.domain[end], "]")
    println(io, "    splitting:                ", pl.splitting)
    println(io, "    splitPrefs")
    println(io, "        splitLength:          ", pl.splitPrefs.splitLength)
    println(io, "        splitMaxLength:       ", pl.splitPrefs.splitMaxLength)
    println(io, "    blowup:                   ", pl.blowup)
    println(io, "    blowupPrefs")
    println(io, "        exponentTol:          ", pl.blowupPrefs.exponentTol)
    println(io, "        maxPoleOrder:         ", pl.blowupPrefs.maxPoleOrder)
    println(io, "        defaultSingType:      '", pl.blowupPrefs.defaultSingType, "'")
    println(io, "    enableDeltaFunctions:     ", pl.enableDeltaFunctions)
    println(io, "    deltaPrefs")
    println(io, "        deltaTol:             ", pl.deltaPrefs.deltaTol)
    println(io, "        proximityTol:         ", pl.deltaPrefs.proximityTol)
    println(io, "    cheb2Prefs")
    println(io, "        chebfun2eps:          ", pl.cheb2Prefs.chebfun2eps)
    println(io, "        maxRank:              ", pl.cheb2Prefs.maxRank)
    println(io, "        sampleTest:           ", pl.cheb2Prefs.sampleTest)
    println(io, "    cheb3Prefs")
    println(io, "        chebfun3eps:          ", pl.cheb3Prefs.chebfun3eps)
    println(io, "        maxRank:              ", pl.cheb3Prefs.maxRank)
    println(io, "        sampleTest:           ", pl.cheb3Prefs.sampleTest)
    println(io, "        constructor:          ", pl.cheb3Prefs.constructor)
    println(io, "    tech:                     @", lowercase(string(nameof(pl.tech))))
    println(io, "    techPrefs")
    tp = techPref(pl.tech, pl.techPrefs)
    for k in fieldnames_m(tp)
        println(io, "        ", rpad(string(k) * ":", 22), getproperty(tp, k))
    end
end
