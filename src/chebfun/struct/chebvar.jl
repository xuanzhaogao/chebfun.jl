# Top-level chebvar.m.

"""
    @chebvar x y z
    @chebvar x y z [a b]
    x, y = chebvar("x", "y", "[a b]")

Port of chebfun/chebvar.m: short-cut for constructing CHEBFUN variables.
`@chebvar arg1 arg2 ...` is short-hand for

    arg1 = chebfun(identity)   # MATLAB: arg1 = chebfun('arg1')
    arg2 = chebfun(identity)   # ...

in the current scope.  A last argument that is not a variable name is the
domain: `@chebvar x y [0 1]` constructs the CHEBFUN objects on `[0, 1]`.  The
CHEBFUNs are created according to the current default preferences.

(MATLAB's command syntax `chebvar x` assigns in the caller's workspace, which
a Julia function cannot do; hence the macro.  The function form
`chebvar(names...)` takes the arguments as strings, as in MATLAB, and returns
the CHEBFUN (a tuple of CHEBFUNs for several names).)

Example:

    @chebvar x
    f = sin(x)
"""
macro chebvar(args...)
    isempty(args) && return :(nothing)
    args = collect(Any, args)
    domExpr = nothing
    # The last entry may be a domain:
    if !(args[end] isa Symbol)
        domExpr = pop!(args)
    end
    for a in args
        a isa Symbol || throw(ArgumentError("CHEBFUN:chebvar:badName: Not a valid variable name."))
    end
    domArg = domExpr === nothing ? :(nothing) : esc(domExpr)
    names = [String(a) for a in args]
    tmp = gensym("chebvar")
    assigns = [:($(esc(args[k])) = $tmp[$k]) for k in eachindex(args)]
    return quote
        $tmp = $(_chebvar_make)($names, $domArg)
        $(assigns...)
        nothing
    end
end

function chebvar(varargin::Union{AbstractString,Symbol}...)
    # Trivial case:
    if isempty(varargin)
        return nothing
    end
    names = String[String(v) for v in varargin]
    dom = nothing
    # Locate valid variable names:
    isVar = [Base.isidentifier(v) for v in names]
    # The last entry may be a domain:
    if !all(isVar)
        dom = _chebvar_str2num(names[end])
        if !(dom === nothing || isempty(dom))
            pop!(names)
            pop!(isVar)
        end
    end
    # Check validity of variable name:
    if !all(isVar)
        cheb_error("CHEBFUN:chebvar:badName", "Not a valid variable name.")
    end
    out = _chebvar_make(names, dom)
    return length(out) == 1 ? out[1] : Tuple(out)
end

# Construct the CHEBFUN variables `names` on `dom` (nothing: default domain).
function _chebvar_make(names, dom)
    # Acquire some preferences:
    pref = chebfunpref()
    if dom === nothing || isempty(dom)
        dom = pref.domain
    end
    dom = Float64.(vec(collect(dom)))
    out = Vector{ChebFun}(undef, length(names))
    # Loop over each of the inputs:
    for k in length(names):-1:1
        # (MATLAB: op = eval(['@(' name ')' name]), the identity.)
        out[k] = chebfun(identity, dom, pref)
    end
    return out
end

# MATLAB str2num for a numeric vector such as "[0 10]" or "[-pi, pi]"
# (returns nothing if the string is not a numeric vector).
function _chebvar_str2num(s::AbstractString)
    t = strip(s)
    t = replace(t, r"^\[" => "", r"\]$" => "")
    parts = split(strip(t), r"[\s,]+"; keepempty = false)
    vals = Float64[]
    for p in parts
        v = _chebvar_parsenum(p)
        v === nothing && return nothing
        push!(vals, v)
    end
    return vals
end
function _chebvar_parsenum(p::AbstractString)
    sgn = 1.0
    q = p
    if startswith(q, "-")
        sgn = -1.0
        q = q[2:end]
    elseif startswith(q, "+")
        q = q[2:end]
    end
    lq = lowercase(q)
    lq == "pi" && return sgn * pi
    lq == "inf" && return sgn * Inf
    v = tryparse(Float64, q)
    return v === nothing ? nothing : sgn * v
end
