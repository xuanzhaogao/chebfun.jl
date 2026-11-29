# Port of @cheboppref (preferences for CHEBOP and LINOP solvers).
#
# (The @cheboppref class belongs to the chebop component in DESIGN.md; it is
# ported here because the linop methods (linsolve, eigs, expm, matrix,
# testConvergence, ...) need it.)

"""
    cheboppref()
    cheboppref(s::MStruct)          # override the fields given in s
    cheboppref(p::ChebopPref)       # returns p

Port of the CHEBOPPREF constructor: a copy of the current default
preferences for CHEBOP/LINOP solvers.  Preferences (MATLAB defaults):

* `bvpTol` (5e-13): tolerance for solving linear and nonlinear BVPs.
* `domain` ([-1, 1]): default domain.
* `discretization` ("values"): "values" / "coeffs", or a discretization
  constructor `chebcolloc2`, `chebcolloc1`, `ultraS`, `trigcolloc`,
  `trigspec` (strings "collocation", "ultraspherical", ... are deprecated
  aliases and are converted with a warning).
* `scale` (NaN), `damping` (true), `display` ("off").
* `happinessCheck` (`standardCheck`): may also be "classic", "plateau",
  "strict", "loose", "happiness", "linopV4".
* `ivpAbsTol` (1e5*eps), `ivpRelTol` (100*eps), `ivpRestartSolver` (true),
  `ivpSolver` (`chebfun_ode113`).
* `lambdaMin` (1e-6), `maxDimension` (4096), `maxIter` (25),
  `minDimension` (32), `plotting` ("off"), `vectorize` (true).

`p.name` reads a preference, `p.name = v` assigns it (the assignment
modifies `p`; MATLAB objects are values, so copy a preference object with
`copy(p)` before modifying one you do not own).
"""
function cheboppref(inPref::MStruct = MStruct())
    outList = copy(_cheboppref_manageDefaultPrefs("get"))
    for field1 in fieldnames_m(inPref)
        if isfield(outList, field1)
            cur = getproperty(outList, field1)
            if cur isa MStruct
                setproperty!(outList, field1,
                             chebpref_mergePrefStructs(cur, getproperty(inPref, field1)))
            else
                setproperty!(outList, field1, getproperty(inPref, field1))
            end
        else
            cheb_error("CHEBFUN:CHEBOPPREF:cheboppref:badPref", "Unrecognized preference name.")
        end
    end
    return ChebopPref(outList)
end
cheboppref(p::ChebopPref) = p
cheboppref(::Nothing) = cheboppref()
function cheboppref(s::Union{AbstractString,Symbol}, args...)
    if isempty(args)
        cheb_error("CHEBFUN:CHEBOPPREF:cheboppref:deprecated",
                   "cheboppref() no longer supports queries of the form cheboppref('prop').\n" *
                   "Please use cheboppref().prop.")
    else
        cheb_error("CHEBFUN:CHEBOPPREF:cheboppref:deprecated",
                   "cheboppref() no longer supports assignment via cheboppref('prop', val).\n" *
                   "Please use cheboppref.setDefaults('prop', val).")
    end
end
cheboppref(a, b, args...) =
    cheb_error("CHEBFUN:CHEBOPPREF:cheboppref:inputs", "Too many input arguments.")

Base.copy(p::ChebopPref) = ChebopPref(copy(_prefList(p)))

# Port of cheboppref/subsasgn: parse the discretization and IVP solver values.
function Base.setproperty!(p::ChebopPref, k::Symbol, v)
    k === :prefList && return setfield!(p, :prefList, v)
    v = cheboppref_parseDiscretization(v)
    v = cheboppref_parseIVPsolver(v)
    pl = _prefList(p)
    isfield(pl, k) && setproperty!(pl, k, v)
    return p
end

"""
    display(p::ChebopPref)

Port of cheboppref/display.
"""
function Base.show(io::IO, pref::ChebopPref)
    valueCol = 24
    padString(s) = s * repeat(" ", max(valueCol - length(s), 0))
    prefList = _prefList(pref)
    _fstr(v) = v isa Function ? String(nameof(v)) : string(v)
    println(io, "cheboppref object with the following preferences:")
    println(io, padString("    bvpTol:"), @sprintf("%g", prefList.bvpTol))
    println(io, padString("    domain:"), @sprintf("[%g, %g]", prefList.domain[1], prefList.domain[end]))
    println(io, padString("    discretization:"), _fstr(prefList.discretization))
    println(io, padString("    damping:"), Int(prefList.damping))
    println(io, padString("    display:"), prefList.display)
    println(io, padString("    happinessCheck:"), _fstr(prefList.happinessCheck))
    println(io, padString("    ivpAbsTol:"), @sprintf("%g", prefList.ivpAbsTol))
    println(io, padString("    ivpRelTol:"), @sprintf("%g", prefList.ivpRelTol))
    println(io, padString("    ivpRestartSolver:"), Int(prefList.ivpRestartSolver))
    println(io, padString("    ivpSolver:"), _fstr(prefList.ivpSolver))
    println(io, padString("    lambdaMin:"), @sprintf("%g", prefList.lambdaMin))
    println(io, padString("    maxDimension:"), prefList.maxDimension)
    println(io, padString("    maxIter:"), prefList.maxIter)
    println(io, padString("    minDimension:"), prefList.minDimension)
    println(io, padString("    plotting:"), prefList.plotting)
    print(io, padString("    vectorize:"), Int(prefList.vectorize))
end

"""
    cheboppref_getFactoryDefaults()

Port of `cheboppref.getFactoryDefaults`: a CHEBOPPREF with the factory
default preferences.
"""
cheboppref_getFactoryDefaults() = ChebopPref(cheboppref_factoryDefaultPrefs())

"""
    cheboppref_setDefaults(...)

Port of `cheboppref.setDefaults`: `cheboppref_setDefaults("factory")`,
`cheboppref_setDefaults(p::ChebopPref)`, `cheboppref_setDefaults(s::MStruct)`
or `cheboppref_setDefaults(name1, val1, name2, val2, ...)`.
"""
cheboppref_setDefaults(varargin...) =
    chebpref_setDefaults(inPref -> cheboppref(inPref),
                         (args...) -> _cheboppref_manageDefaultPrefs(args...),
                         varargin...)

const _CHEBOPPREF_DEFAULTS = Ref{Union{Nothing,MStruct}}(nothing)

# Port of the private static method cheboppref.manageDefaultPrefs.
function _cheboppref_manageDefaultPrefs(varargin...)
    if _CHEBOPPREF_DEFAULTS[] === nothing
        _CHEBOPPREF_DEFAULTS[] = cheboppref_factoryDefaultPrefs()
    end
    cmd = String(varargin[1])
    if cmd == "get"
        return _CHEBOPPREF_DEFAULTS[]::MStruct
    elseif cmd == "set-factory"
        _CHEBOPPREF_DEFAULTS[] = cheboppref_factoryDefaultPrefs()
    elseif cmd == "set"
        args = collect(Any, varargin[2:end])
        if args[1] isa MStruct
            _CHEBOPPREF_DEFAULTS[] = args[1]
        else
            defaultPrefs = _CHEBOPPREF_DEFAULTS[]::MStruct
            while !isempty(args)
                prefName = Symbol(args[1])
                prefValue = args[2]
                prefValue = cheboppref_parseDiscretization(prefValue)
                prefValue = cheboppref_parseHappinessCheck(prefValue)
                prefValue = cheboppref_parseIVPsolver(prefValue)
                if isfield(defaultPrefs, prefName)
                    setproperty!(defaultPrefs, prefName, prefValue)
                else
                    cheb_error("CHEBFUN:CHEBOPPREF:cheboppref:badPref",
                               "Unrecognized preference name.")
                end
                deleteat!(args, 1:2)
            end
        end
    end
    return nothing
end

# Look up a function of this module by name at run time (for preference
# defaults whose functions are ported by other components).
_cheboppref_fun(name::Symbol, default) =
    isdefined(@__MODULE__, name) ? getfield(@__MODULE__, name) : default

"""Port of the private static method `cheboppref.factoryDefaultPrefs`."""
function cheboppref_factoryDefaultPrefs()
    factoryPrefs = MStruct()
    factoryPrefs.bvpTol = 5e-13
    factoryPrefs.domain = [-1.0, 1.0]
    factoryPrefs.discretization = "values"
    factoryPrefs.scale = NaN
    factoryPrefs.damping = true
    factoryPrefs.display = "off"
    factoryPrefs.happinessCheck = standardCheck
    factoryPrefs.ivpAbsTol = 1e5 * eps()
    factoryPrefs.ivpRelTol = 100 * eps()
    factoryPrefs.ivpRestartSolver = true
    factoryPrefs.ivpSolver = _cheboppref_fun(:chebfun_ode113, "ode113")
    factoryPrefs.lambdaMin = 1e-6
    factoryPrefs.maxDimension = 4096
    factoryPrefs.maxIter = 25
    factoryPrefs.minDimension = 32
    factoryPrefs.plotting = "off"
    factoryPrefs.vectorize = true
    return factoryPrefs
end

_cheboppref_strin(val, list) =
    (val isa AbstractString || val isa Symbol) && any(s -> lowercase(String(val)) == lowercase(s), list)

"""
    cheboppref_parseDiscretization(val)

Port of `cheboppref.parseDiscretization`: convert the deprecated
discretization strings to discretization constructors (with a warning).
"""
function cheboppref_parseDiscretization(val)
    if _cheboppref_strin(val, ("ultraspherical", "ultraS"))
        cheb_warn("CHEBOPPREF:PARSEDISCRETIZATION",
                  "'ULTRAS'/'ULTRASPHERICAL' is deprecated. \nPlease use 'COEFFS'/@ultraS.")
        val = ultraS
    elseif _cheboppref_strin(val, ("chebcolloc2", "collocation", "colloc2"))
        cheb_warn("CHEBOPPREF:PARSEDISCRETIZATION",
                  "'COLLOCATION'/'COLLOC2'/'CHEBCOLLOC2' is deprecated. \nPlease use 'VALUES'/@chebcolloc2.")
        val = chebcolloc2
    elseif _cheboppref_strin(val, ("chebcolloc1", "colloc1"))
        cheb_warn("CHEBOPPREF:PARSEDISCRETIZATION",
                  "'COLLOC1'/'CHEBCOLLOC1' is deprecated. \nPlease use 'VALUES'/@chebcolloc2.")
        val = chebcolloc1
    elseif _cheboppref_strin(val, ("trigcolloc", "periodic"))
        cheb_warn("CHEBOPPREF:PARSEDISCRETIZATION",
                  "'TRIGCOLLOC'/'PERIODIC' is deprecated. \nPlease use 'VALUES'/@trigcolloc.")
        val = trigcolloc
    end
    return val
end

"""
    cheboppref_parseHappinessCheck(val)

Port of `cheboppref.parseHappinessCheck`: convert happiness check names to
the check functions.
"""
function cheboppref_parseHappinessCheck(val)
    if _cheboppref_strin(val, ("classic", "classicCheck"))
        val = classicCheck
    elseif _cheboppref_strin(val, ("plateau", "plateauCheck"))
        val = plateauCheck
    elseif _cheboppref_strin(val, ("strict", "strictCheck"))
        val = strictCheck
    elseif _cheboppref_strin(val, ("loose", "looseCheck"))
        val = looseCheck
    elseif _cheboppref_strin(val, ("happiness", "happinessCheck"))
        val = happinessCheck
    elseif _cheboppref_strin(val, ("linopV4", "linopV4Check"))
        val = linopV4Check
    end
    return val
end

"""
    cheboppref_parseIVPsolver(val)

Port of `cheboppref.parseIVPsolver`: the names "ode113", "ode15s", "ode45",
"ode78", "ode89" (strings or functions of that name) are converted to the
CHEBFUN versions `chebfun_ode113`, ... (if available).
"""
function cheboppref_parseIVPsolver(val)
    names = ("ode113", "ode15s", "ode45", "ode78", "ode89")
    nm = val isa Function ? String(nameof(val)) : nothing
    if nm !== nothing && any(s -> lowercase(nm) == s, names)
        val = _cheboppref_fun(Symbol("chebfun_" * lowercase(nm)), val)
    elseif _cheboppref_strin(val, names)
        val = _cheboppref_fun(Symbol("chebfun_" * lowercase(String(val))), val)
    end
    return val
end
