# odeset / odeget / bvpset / bvpget: MATLAB-compatible option structures for
# the ODE and BVP solvers.
#
# Options are stored in an `MStruct` holding *all* property names of MATLAB's
# odeset (bvpset); unset properties hold `nothing` (MATLAB `[]`).  Use
# `odeget(opts, name, default)` (or `_isemptyval(opts.Name)`) to test them.

const _ODESET_NAMES = ["AbsTol", "BDF", "Events", "InitialStep", "Jacobian",
    "JConstant", "JPattern", "Mass", "MassSingular", "MaxOrder", "MaxStep",
    "MinStep", "NonNegative", "NormControl", "OutputFcn", "OutputSel",
    "Refine", "RelTol", "Stats", "Vectorized", "MStateDependence",
    "MvPattern", "InitialSlope"]

const _BVPSET_NAMES = ["AbsTol", "RelTol", "SingularTerm", "FJacobian",
    "BCJacobian", "Stats", "Nmax", "Vectorized"]

# Resolve a (possibly abbreviated, case-insensitive) property name.
function _ode_propname(names::Vector{String}, name, fname::String)
    s = String(name isa Symbol ? String(name) : name)
    ls = lowercase(s)
    for n in names
        lowercase(n) == ls && return n
    end
    cands = [n for n in names if startswith(lowercase(n), ls)]
    if isempty(cands)
        cheb_error("MATLAB:$fname:InvalidPropName",
                   "Unrecognized property name '$s'.")
    elseif length(cands) > 1
        cheb_error("MATLAB:$fname:AmbiguousPropName",
                   "Ambiguous property name '$s' ($(join(cands, ", "))).")
    end
    return cands[1]
end

function _ode_setopts(names::Vector{String}, fname::String, args...)
    opts = MStruct(Dict{Symbol,Any}(Symbol(n) => nothing for n in names))
    i = 1
    # Leading structs are merged in (later ones take precedence).
    while i <= length(args) && (args[i] isa MStruct || args[i] === nothing)
        s = args[i]
        if s isa MStruct
            for n in names
                if isfield(s, n)
                    v = getproperty(s, Symbol(n))
                    _isemptyval(v) || setproperty!(opts, Symbol(n), v)
                end
            end
        end
        i += 1
    end
    rest = args[i:end]
    isodd(length(rest)) && cheb_error("MATLAB:$fname:NoPropValue",
        "Expected a property value after each property name.")
    for k in 1:2:length(rest)
        (rest[k] isa AbstractString || rest[k] isa Symbol) ||
            cheb_error("MATLAB:$fname:NoPropName",
                       "Expected argument $(i+k-1) to be a string property name.")
        n = _ode_propname(names, rest[k], fname)
        setproperty!(opts, Symbol(n), rest[k+1])
    end
    return opts
end

"""
    opts = odeset(name, value, ...)
    opts = odeset(oldopts, name, value, ...)
    opts = odeset(oldopts, newopts)
    opts = odeset()

MATLAB-compatible `odeset`.  Returns an `MStruct` with all MATLAB odeset
properties (`AbsTol, BDF, Events, InitialStep, Jacobian, JConstant, JPattern,
Mass, MassSingular, MaxOrder, MaxStep, MinStep, NonNegative, NormControl,
OutputFcn, OutputSel, Refine, RelTol, Stats, Vectorized, MStateDependence,
MvPattern, InitialSlope`); unset properties are `nothing`.  Property names are
case-insensitive and may be abbreviated (unique prefix).  As in MATLAB, fields
of `oldopts` that are not odeset properties are dropped.

Values follow MATLAB: on/off flags may be given as `"on"`/`"off"` or `Bool`;
`Events` is a function `(t, y) -> (value, isterminal, direction)`; `Mass` a
matrix or a function `M(t)` (`MStateDependence = "none"`) / `M(t, y)`;
`Jacobian` a matrix or a function `J(t, y)`; `OutputFcn` a function
`(t, y, flag) -> status` with `flag` one of `"init"`, `""`, `"done"`.
"""
odeset(args...) = _ode_setopts(_ODESET_NAMES, "odeset", args...)

"""
    bvpset(name, value, ...)  /  bvpset(oldopts, name, value, ...)

MATLAB-compatible `bvpset` (properties `AbsTol, RelTol, SingularTerm,
FJacobian, BCJacobian, Stats, Nmax, Vectorized`).  See [`odeset`](@ref).
"""
bvpset(args...) = _ode_setopts(_BVPSET_NAMES, "bvpset", args...)

"""
    odeget(opts, name, default = nothing)

Value of property `name` in the options structure `opts` (case-insensitive,
abbreviations allowed), or `default` if it is unset (`nothing`/empty) or
`opts` is `nothing`.
"""
function odeget(opts, name, default = nothing)
    opts === nothing && return default
    opts isa MStruct || cheb_error("MATLAB:odeget:OptsNotStruct",
                                   "First argument must be an options structure created with ODESET.")
    s = String(name isa Symbol ? String(name) : name)
    # Exact field (also non-odeset fields of a plain MStruct)
    if isfield(opts, s)
        return getfield_default(opts, Symbol(s), default)
    end
    n = _ode_propname(_ODESET_NAMES, s, "odeget")
    return isfield(opts, n) ? getfield_default(opts, Symbol(n), default) : default
end

"""
    bvpget(opts, name, default = nothing)

MATLAB-compatible `bvpget`.
"""
function bvpget(opts, name, default = nothing)
    opts === nothing && return default
    s = String(name isa Symbol ? String(name) : name)
    if isfield(opts, s)
        return getfield_default(opts, Symbol(s), default)
    end
    n = _ode_propname(_BVPSET_NAMES, s, "bvpget")
    return isfield(opts, n) ? getfield_default(opts, Symbol(n), default) : default
end

# MATLAB 'on'/'off' option value -> Bool
_ode_onoff(v::Bool) = v
_ode_onoff(v::Number) = v != 0
_ode_onoff(v::AbstractString) = lowercase(v) in ("on", "yes", "true")
_ode_onoff(v::Symbol) = _ode_onoff(String(v))
_ode_onoff(::Nothing) = false
