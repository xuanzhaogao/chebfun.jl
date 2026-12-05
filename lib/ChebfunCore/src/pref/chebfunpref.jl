# ChebfunPref: port of @chebfunpref and @chebpref.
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

# ------------------------------------------------------------------ chebpref --
"""
    ChebPref

Abstract preference class (port of @chebpref): concrete subtypes hold an
MStruct `prefList`.  `p.name` reads `prefList.name`; `p.name = v` assigns an
existing field.  Static methods: `chebpref_mergePrefStructs`,
`chebpref_setDefaults`.
"""
abstract type ChebPref end

_prefList(p::ChebPref) = getfield(p, :prefList)

# Generic subsref / subsasgn of @chebpref (subclasses may override).
function Base.getproperty(p::ChebPref, k::Symbol)
    k === :prefList && return _prefList(p)
    pl = _prefList(p)
    isfield(pl, k) || throw(ChebfunError("MATLAB:nonExistentField",
                                         "Reference to non-existent field '$k'."))
    return getproperty(pl, k)
end
function Base.setproperty!(p::ChebPref, k::Symbol, v)
    k === :prefList && return setfield!(p, :prefList, v)
    pl = _prefList(p)
    isfield(pl, k) && setproperty!(pl, k, v)
    return p
end

"""
    chebpref_mergePrefStructs(pref1, pref2)

Port of `chebpref.mergePrefStructs`: merge the MStructs of preferences
`pref1` and `pref2`; fields of `pref2` override those of `pref1` (shallow).
"""
function chebpref_mergePrefStructs(pref1::MStruct, pref2::MStruct)
    pref1 = copy(pref1)
    for field in fieldnames_m(pref2)
        v = getproperty(pref2, field)
        setproperty!(pref1, field, v isa MStruct ? copy(v) : v)
    end
    return pref1
end

"""
    chebpref_setDefaults(makeSC, manageSCDefaults, args...)

Port of the hidden static method `chebpref.setDefaults`, the common part of
`chebfunpref.setDefaults` and `cheboppref.setDefaults`.  `makeSC` makes a
preference object of the subclass from an MStruct; `manageSCDefaults(cmd,
args...)` manages the stored defaults ("set-factory", "set").
"""
function chebpref_setDefaults(makeSC, manageSCDefaults, varargin...)
    nargs = length(varargin)

    if nargs < 1
        cheb_error("CHEBFUN:CHEBPREF:chebpref:notEnoughArguments", "Not enough arguments.")
    end

    if nargs == 1
        a = varargin[1]
        if a isa MStruct
            a = makeSC(a)
        end

        if (a isa AbstractString || a isa Symbol) && String(a) == "factory"
            manageSCDefaults("set-factory")
        elseif a isa ChebPref
            manageSCDefaults("set", copy(_prefList(a)))
        else
            cheb_error("CHEBFUN:CHEBPREF:chebpref:badArg",
                       "When calling chebpref.setDefaults() with just one argument, " *
                       "that argument must be 'factory', a subclass of CHEBPREF, " *
                       "or a MATLAB structure.")
        end
    elseif iseven(nargs)
        manageSCDefaults("set", varargin...)
    else
        cheb_error("CHEBFUN:CHEBPREF:chebpref:unpairedArg",
                   "Unpaired argument in name-value pair list.")
    end
    return nothing
end

# --------------------------------------------------------------- chebfunpref --
"""
    ChebfunPref

Port of @chebfunpref: preferences for the CHEBFUN constructor and related
classes.  See `chebfunpref`.
"""
mutable struct ChebfunPref <: ChebPref
    prefList::MStruct
end

"""Factory default preferences (port of `chebfunpref.factoryDefaultPrefs`)."""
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

const _CHEBFUNPREF_LOCK = ReentrantLock()
const _CHEBFUNPREF_DEFAULTS = Ref{Union{Nothing,MStruct}}(nothing)

# A process-default snapshot owns array-valued settings such as column
# tolerances. In other callers MStruct's shallow array-copy rules still apply.
_chebfunpref_copy_default(value) = value
_chebfunpref_copy_default(value::AbstractArray) = copy(value)
function _chebfunpref_copy_default(s::MStruct)
    d = copy(_mdict(s))
    for (k, v) in d
        if v isa Union{MStruct,AbstractArray}
            d[k] = _chebfunpref_copy_default(v)
        end
    end
    return MStruct(d)
end

# Port of the private static method chebfunpref.manageDefaultPrefs('get').
function _chebfunpref_defaults()
    if _CHEBFUNPREF_DEFAULTS[] === nothing
        _CHEBFUNPREF_DEFAULTS[] = chebfunpref_factoryDefaultPrefs()
    end
    return _CHEBFUNPREF_DEFAULTS[]::MStruct
end

"""
    _pref_techtype(t)

Normalise a tech specification to a Julia type: a type (`ChebTech2`), a
constructor function (`chebtech2`, MATLAB `@chebtech2`) or a string
(`"chebtech2"`, `"@chebtech2"`).
"""
_pref_techtype(t::Type) = t
function _pref_techtype(t::Union{AbstractString,Symbol})
    s = lowercase(replace(String(t), "@" => ""))
    s == "chebtech1" && return ChebTech1
    s == "chebtech2" && return ChebTech2
    s == "trigtech" && return TrigTech
    cheb_error("CHEBFUN:CHEBFUNPREF:tech:unknown", "Unknown tech '$(t)'.")
end
function _pref_techtype(t::Function)
    s = String(nameof(t))
    if s in ("chebtech1", "chebtech2", "trigtech")
        return _pref_techtype(s)
    end
    return t
end
_pref_techtype(t) = t

# Normalise the 'tech' field of a struct of preferences (if present).
function _pref_normalizeTech!(s::MStruct)
    if isfield(s, :tech) && !(getproperty(s, :tech) isa Type)
        v = getproperty(s, :tech)
        _isemptyval(v) || setproperty!(s, :tech, _pref_techtype(v))
    end
    return s
end

"""
    chebfunpref()
    chebfunpref(s::MStruct)            # override fields given in s
    chebfunpref(p::ChebfunPref)        # returns a copy
    chebfunpref(p::ChebfunPref, q)     # q (ChebfunPref or MStruct) merged into p
    chebfunpref(; kw...)               # keyword overrides, e.g. splitting=true

Construct a preference object (port of the MATLAB `chebfunpref` constructor).
`chebfunpref()` is a copy of the current default preferences.  Fields of `s`
(or `q`) that are not top-level preferences are tech preferences
(`chebfunpref(MStruct(maxLength = 100))` sets `techPrefs.maxLength`); struct
valued fields (`splitPrefs`, `techPrefs`, ...) are merged.

Preferences: `domain`, `splitting`, `splitPrefs.splitLength`,
`splitPrefs.splitMaxLength`, `blowup`, `blowupPrefs.exponentTol`,
`blowupPrefs.maxPoleOrder`, `blowupPrefs.defaultSingType`,
`enableDeltaFunctions`, `deltaPrefs.deltaTol`, `deltaPrefs.proximityTol`,
`enableFunqui`, `tech` (`ChebTech2`, `ChebTech1`, `TrigTech`), `techPrefs`
(see `techPref(ChebTech2)`: `chebfuneps`, `maxLength`, `fixedLength`,
`minSamples`, `extrapolate`, `sampleTest`, `refinementFunction`,
`happinessCheck`, `useTurbo`, ...), `cheb2Prefs`, `cheb3Prefs`.

`p.name` reads a preference (tech preferences may be read directly, e.g.
`p.chebfuneps`); `p.name = v` assigns it (unknown names go into `techPrefs`).
"""
function chebfunpref(inPrefList::MStruct = MStruct(); kw...)
    outList = lock(() -> _chebfunpref_copy_default(_chebfunpref_defaults()), _CHEBFUNPREF_LOCK)
    _chebfunpref_merge_into!(outList, _pref_normalizeTech!(copy(inPrefList)))
    if !isempty(kw)
        _chebfunpref_merge_into!(outList, _pref_normalizeTech!(MStruct(; kw...)))
    end
    return ChebfunPref(outList)
end
chebfunpref(p::ChebfunPref) = ChebfunPref(copy(_prefList(p)))
chebfunpref(::Nothing) = chebfunpref()
function chebfunpref(s::Union{AbstractString,Symbol}, args...)
    if isempty(args)
        cheb_error("CHEBFUN:CHEBFUNPREF:chebfunpref:deprecated",
                   "chebfunpref() no longer supports queries of the form chebfunpref('prop').\n" *
                   "Please use chebfunpref().prop.")
    else
        cheb_error("CHEBFUN:CHEBFUNPREF:chebfunpref:deprecated",
                   "chebfunpref() no longer supports assignment via chebfunpref('prop', val).\n" *
                   "Please use chebfunpref.setDefaults('prop', val).")
    end
end
function chebfunpref(p::ChebfunPref, q::ChebfunPref)
    inList = copy(_prefList(q))
    inList.techPrefs = chebpref_mergePrefStructs(techPref(inList.tech), inList.techPrefs)
    outList = copy(_prefList(p))
    _chebfunpref_merge_into!(outList, inList)
    return ChebfunPref(outList)
end
function chebfunpref(p::ChebfunPref, q::MStruct)
    outList = copy(_prefList(p))
    _chebfunpref_merge_into!(outList, _pref_normalizeTech!(copy(q)))
    return ChebfunPref(outList)
end
chebfunpref(p, q) =
    cheb_error("CHEBFUN:CHEBFUNPREF:chebfunpref:badTwoArgCall",
               "When calling CHEBFUNPREF with two arguments, the first must be a " *
               "CHEBFUNPREF, and the second must be a CHEBFUNPREF or a struct.")
chebfunpref(p, q, r, args...) =
    cheb_error("CHEBFUN:CHEBFUNPREF:chebfunpref:tooManyInputs", "Too many input arguments.")

function _chebfunpref_merge_into!(outList::MStruct, inList::MStruct)
    for k in fieldnames_m(inList)
        v = getproperty(inList, k)
        if isfield(outList, k)
            cur = getproperty(outList, k)
            if cur isa MStruct
                # (MATLAB: chebfunpref.mergeTechPrefs(out.(field), in.(field)))
                setproperty!(outList, k, chebfunpref_mergeTechPrefs(cur, v))
            else
                setproperty!(outList, k, v isa MStruct ? copy(v) : v)
            end
        else
            # Unknown top-level names are tech preferences.
            tp = outList.techPrefs
            setproperty!(tp, k, v isa MStruct ? copy(v) : v)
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
    throw(ChebfunError("MATLAB:nonExistentField", "Reference to non-existent field '$k'."))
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
    throw(ChebfunError("MATLAB:nonExistentField", "Reference to non-existent field '$k'."))
end
# MATLAB accepts 0/1 for logical preferences ('extrapolate', 1); `if pref.x`
# needs a Bool in Julia.
const _BOOL_PREFS = (:extrapolate, :sampleTest, :useTurbo, :splitting, :blowup,
                     :enableDeltaFunctions, :enableFunqui)
_prefbool(k::Symbol, v) = (k in _BOOL_PREFS && v isa Real && !(v isa Bool)) ? (v != 0) : v
Base.setproperty!(t::TechPrefsProxy, k::Symbol, v) =
    (setproperty!(_prefList(getfield(t, :pref)).techPrefs, k, _prefbool(k, v)); t)
MStruct(t::TechPrefsProxy) = _proxyfull(t)
isfield(t::TechPrefsProxy, k::Symbol) = isfield(_proxyfull(t), k)
isfield(t::TechPrefsProxy, k::AbstractString) = isfield(_proxyfull(t), Symbol(k))
fieldnames_m(t::TechPrefsProxy) = fieldnames_m(_proxyfull(t))
Base.propertynames(t::TechPrefsProxy) = propertynames(_proxyfull(t))
Base.:(==)(t::TechPrefsProxy, s::MStruct) = _proxyfull(t) == s
Base.:(==)(s::MStruct, t::TechPrefsProxy) = s == _proxyfull(t)
Base.:(==)(t::TechPrefsProxy, u::TechPrefsProxy) = _proxyfull(t) == _proxyfull(u)
Base.isequal(t::TechPrefsProxy, s::MStruct) = isequal(_proxyfull(t), s)
Base.isequal(s::MStruct, t::TechPrefsProxy) = isequal(s, _proxyfull(t))
Base.isequal(t::TechPrefsProxy, u::TechPrefsProxy) = isequal(_proxyfull(t), _proxyfull(u))
Base.show(io::IO, t::TechPrefsProxy) = show(io, _proxyfull(t))
# (As MATLAB's chebfunpref.mergeTechPrefs: the pref's own tech defaults merged
# with its techPrefs are merged onto the defaults of T.)
techPref(T::Type, t::TechPrefsProxy) = techPref(T, getfield(t, :pref))
techPref(T::Type, p::ChebfunPref) = mergestructs(techPref(T), techPref(_prefList(p).tech, _prefList(p).techPrefs))

function Base.setproperty!(p::ChebfunPref, k::Symbol, v)
    pl = _prefList(p)
    if k === :prefList
        setfield!(p, :prefList, v)
    elseif isfield(pl, k)
        setproperty!(pl, k, k === :tech ? _pref_techtype(v) : _prefbool(k, v))
    else
        setproperty!(pl.techPrefs, k, _prefbool(k, v))
    end
    return p
end

Base.hasproperty(p::ChebfunPref, k::Symbol) =
    isfield(_prefList(p), k) || isfield(techPref(_prefList(p).tech, _prefList(p).techPrefs), k)
Base.copy(p::ChebfunPref) = ChebfunPref(copy(_prefList(p)))
isfield(p::ChebfunPref, k::Symbol) = hasproperty(p, k)
isfield(p::ChebfunPref, k::AbstractString) = hasproperty(p, Symbol(k))

# isequal / isequaln of preference objects (NaN == NaN, as MATLAB isequaln).
Base.:(==)(p::ChebfunPref, q::ChebfunPref) = _prefList(p) == _prefList(q)
Base.isequal(p::ChebfunPref, q::ChebfunPref) = isequal(_prefList(p), _prefList(q))

"""
    chebfunpref_setDefaults(name, value, name2, value2, ...)
    chebfunpref_setDefaults([:outer, :inner], value)
    chebfunpref_setDefaults("factory")
    chebfunpref_setDefaults(p::ChebfunPref)
    chebfunpref_setDefaults(s::MStruct)

Port of `chebfunpref.setDefaults`: set the default preferences.  A value
`"factory"` restores the factory value of that preference.
"""
function chebfunpref_setDefaults(varargin...)
    return lock(_CHEBFUNPREF_LOCK) do
        chebpref_setDefaults(chebfunpref, _chebfunpref_manageDefaultPrefs, varargin...)
    end
end

# Port of the private static method chebfunpref.manageDefaultPrefs.
function _chebfunpref_manageDefaultPrefs(cmd, varargin...)
    if cmd == "get"
        return _chebfunpref_copy_default(_chebfunpref_defaults())
    elseif cmd == "set-factory"
        _CHEBFUNPREF_DEFAULTS[] = chebfunpref_factoryDefaultPrefs()
    elseif cmd == "set"
        args = Any[varargin...]
        if args[1] isa MStruct
            _CHEBFUNPREF_DEFAULTS[] = _pref_normalizeTech!(_chebfunpref_copy_default(args[1]))
        else
            defaultPrefs = _chebfunpref_defaults()
            factoryPrefs = chebfunpref_factoryDefaultPrefs()
            while !isempty(args)
                prefName = args[1]
                prefValue = _chebfunpref_copy_default(args[2])
                wantFactory = (prefValue isa AbstractString || prefValue isa Symbol) &&
                              String(prefValue) == "factory"
                if prefName isa Union{AbstractVector,Tuple} && !(prefName isa AbstractString) &&
                   isfield(defaultPrefs, Symbol(prefName[1])) &&
                   isfield(getproperty(defaultPrefs, Symbol(prefName[1])), Symbol(prefName[2]))
                    n1, n2 = Symbol(prefName[1]), Symbol(prefName[2])
                    if wantFactory
                        prefValue = getproperty(getproperty(factoryPrefs, n1), n2)
                    end
                    setproperty!(getproperty(defaultPrefs, n1), n2, prefValue)
                elseif !(prefName isa Union{AbstractVector,Tuple}) &&
                       isfield(defaultPrefs, Symbol(prefName))
                    name = Symbol(prefName)
                    if wantFactory
                        prefValue = getproperty(factoryPrefs, name)
                    end
                    if name === :tech
                        prefValue = _pref_techtype(prefValue)
                    end
                    setproperty!(defaultPrefs, name, prefValue)
                else
                    name = prefName isa Union{AbstractVector,Tuple} ? Symbol(prefName[end]) :
                           Symbol(prefName)
                    if wantFactory
                        defaultPrefs.techPrefs = rmfield(defaultPrefs.techPrefs, name)
                    else
                        setproperty!(defaultPrefs.techPrefs, name, prefValue)
                    end
                end
                popfirst!(args); popfirst!(args)
            end
        end
    end
    return nothing
end

"""Factory-default preferences (port of `chebfunpref.getFactoryDefaults`)."""
function chebfunpref_getFactoryDefaults()
    fd = chebfunpref_factoryDefaultPrefs()
    pref = chebfunpref(fd)
    _prefList(pref).techPrefs = fd.techPrefs
    return pref
end

"""
    chebfunpref_mergeTechPrefs(p1, p2)

Port of `chebfunpref.mergeTechPrefs`: merge two sets of tech preferences
(MStructs, or ChebfunPrefs whose full tech preferences are used); returns an
MStruct.
"""
function chebfunpref_mergeTechPrefs(p1, p2)
    a = p1 isa ChebfunPref ? chebpref_mergePrefStructs(techPref(_prefList(p1).tech), _prefList(p1).techPrefs) :
        (p1 isa TechPrefsProxy ? MStruct(p1) : p1)
    b = p2 isa ChebfunPref ? chebpref_mergePrefStructs(techPref(_prefList(p2).tech), _prefList(p2).techPrefs) :
        (p2 isa TechPrefsProxy ? MStruct(p2) : p2)
    return chebpref_mergePrefStructs(a, b)
end

"""
    techPref(Tech)          -> default tech preferences (MStruct)
    techPref(Tech, s)       -> defaults merged with s

Each tech (ChebTech1/2, TrigTech, ...) defines `techPref(::Type{<:Tech})`.
"""
techPref(T::Type, s::MStruct) = mergestructs(techPref(T), s)

function Base.show(io::IO, p::ChebfunPref)
    pl = _prefList(p)
    tech = pl.tech
    techPrefs = techPref(tech, pl.techPrefs)
    valueCol = 34   # length('    blowup:   ');
    for field in fieldnames_m(techPrefs)
        col = length("        " * string(field) * "  ")
        valueCol = max(valueCol, col)
    end
    pad(s) = rpad(s, valueCol)
    _fmt(v::Bool) = string(Int(v))
    _fmt(v::Integer) = string(v)
    _fmt(v::AbstractFloat) = isinteger(v) && abs(v) < 1e15 ? string(Int(v)) : @sprintf("%g", v)
    _fmt(v) = string(v)
    println(io, "chebfunpref object with the following preferences:")
    println(io, pad("    domain:"), "[", _fmt(pl.domain[1]), ", ", _fmt(pl.domain[end]), "]")
    println(io, pad("    splitting:"), _fmt(pl.splitting))
    println(io, "    splitPrefs")
    println(io, pad("        splitLength:"), _fmt(pl.splitPrefs.splitLength))
    println(io, pad("        splitMaxLength:"), _fmt(pl.splitPrefs.splitMaxLength))
    println(io, pad("    blowup:"), _fmt(pl.blowup))
    println(io, "    blowupPrefs")
    println(io, pad("        exponentTol:"), _fmt(pl.blowupPrefs.exponentTol))
    println(io, pad("        maxPoleOrder:"), _fmt(pl.blowupPrefs.maxPoleOrder))
    println(io, pad("        defaultSingType:"), "'", pl.blowupPrefs.defaultSingType, "'")
    println(io, pad("    enableDeltaFunctions:"), _fmt(pl.enableDeltaFunctions))
    println(io, "    deltaPrefs")
    println(io, pad("        deltaTol:"), _fmt(pl.deltaPrefs.deltaTol))
    println(io, pad("        proximityTol:"), _fmt(pl.deltaPrefs.proximityTol))
    println(io, "    cheb2Prefs")
    println(io, pad("        chebfun2eps:"), _fmt(pl.cheb2Prefs.chebfun2eps))
    println(io, pad("        maxRank:"), _fmt(pl.cheb2Prefs.maxRank))
    println(io, pad("        sampleTest:"), _fmt(pl.cheb2Prefs.sampleTest))
    println(io, "    cheb3Prefs")
    println(io, pad("        chebfun3eps:"), _fmt(pl.cheb3Prefs.chebfun3eps))
    println(io, pad("        maxRank:"), _fmt(pl.cheb3Prefs.maxRank))
    println(io, pad("        sampleTest:"), _fmt(pl.cheb3Prefs.sampleTest))
    println(io, pad("        constructor:"), pl.cheb3Prefs.constructor)
    println(io, pad("    tech:"), "@", lowercase(string(tech isa Type ? nameof(tech) : tech)))
    println(io, "    techPrefs")
    for field in fieldnames_m(techPrefs)
        v = getproperty(techPrefs, field)
        printStr = pad("        " * string(field) * ":")
        if v === nothing || (v isa AbstractArray && isempty(v))
            println(io, printStr, "empty")
        elseif v isa AbstractString
            println(io, printStr, "'", v, "'")
        elseif v isa AbstractArray
            println(io, printStr, "double array")
        elseif v isa Bool
            println(io, printStr, Int(v))
        elseif v isa AbstractFloat || v isa Integer
            println(io, printStr, @sprintf("%0.16g", v))
        else
            println(io, printStr, typeof(v))
        end
    end
end
