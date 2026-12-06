# Port of @chebfun/chebfun.m: the CHEBFUN constructor, the private parseInputs,
# vectorCheck, vec and str2op utilities of that file.

"""
    chebfun(op, [dom], [n], options...; kw...)

Construct a ChebFun (port of the MATLAB `chebfun` constructor).

`chebfun(F)` constructs a ChebFun representing `F` on [-1, 1].  `F` may be

* a Julia function (evaluated pointwise, e.g. `x -> exp(x)*sin(5x)`); if it
  returns a vector/tuple of length m at each point the result is an
  "array-valued" ChebFun with m columns,
* a `VecOp` (a vectorised function, called on a whole column of points),
* a vector or n x m matrix of values at 2nd-kind Chebyshev points,
* a string such as `"sin(x)"` or `"pi"` (simple MATLAB expressions only),
* a ChebFun (`chebfun(f)` is `chebfun(x -> feval(f, x))`),
* a vector of the above (MATLAB cell array `{F1, ..., Fk}`), one per interval
  of `ENDS`: `chebfun([x -> sin(x), x -> cos(x)], [-1, 0, 1])`,
* a vector of FUN objects (`chebfun(f.funs)`).

`chebfun()` returns an empty ChebFun.

Further (positional) arguments mirror MATLAB:

* `chebfun(F, [a, b])` / `chebfun(F, ENDS)`: domain, with breakpoints; the
  domain must be the second argument.
* `chebfun(F, N)`: interpolate at N 2nd-kind Chebyshev points.
* `chebfun(A, "chebkind", 1)`, `chebfun(A, "equi")`: data at 1st-kind or
  equispaced points.
* `chebfun(C, "coeffs")`: Chebyshev coefficients.
* `chebfun(F, PREF)` with a `ChebfunPref` (or an `MStruct` of preferences),
  and/or name-value pairs `chebfun(F, [a, b], "prop1", val1, ...)`, e.g.
  `"splitting", "on"`, `"blowup", "on"`, `"exps", [e1, e2]`, `"eps", tol`,
  `"maxdegree", n`, `"splitLength", n`, `"splitMaxLength", n`, `"minsamples", n`,
  `"resampling", "on"`, `"tech", ChebTech1`, `"vscale", v`, `"hscale", h`,
  `"singType", ["pole", "sing"]`, `"extrapolate", true`, `"sampleTest", false`,
  ... (any preference name).  Name-value pairs take priority over PREF; at
  most one PREF may be given.
* flags: `"vectorize"`, `"novectorcheck"`, `"vectorcheck", "off"`,
  `"doublelength"`, `"turbo"`, `"periodic"`/`"trig"`, `"trunc", n`.
* `chebfun("--version")` prints the version (`"--update"` is not supported).

Keyword arguments are an extra Julia convenience: flags as `kw = true`
(`trig = true`, `splitting = true`, `vectorize = true`, ...) and preferences as
`name = value` (`eps = 1e-10`, `maxdegree = 100`, ...).
"""
Base.@nospecializeinfer chebfun(@nospecialize(op::Function), @nospecialize(args...); kw...) =
    _chebfun_construct((op, args...), kw)::ChebFun

Base.@nospecializeinfer chebfun(@nospecialize(args...); kw...) =
    _chebfun_construct(args, kw)

"""
    chebfun(::Type{T}, op, domain, [n], options...; kw...)

Construct a smooth, bounded Chebfun with coefficients and breakpoint
values of type `T` (`Float64` or `ComplexF64`). The callback is
sampled pointwise, or on whole grids if wrapped in `VecOp`.
"""
Base.@nospecializeinfer function chebfun(::Type{T}, @nospecialize(op::Function), domain,
                                          @nospecialize(args...); kw...) where {T<:Union{Float64,ComplexF64}}
    return _chebfun_construct((op, domain, args...), kw, T)::ChebFun
end

# Keep the constructor body cached when a downstream package adds a
# conversion method to the public generic (e.g. for a ChebMatrix).
Base.@nospecializeinfer function _chebfun_construct(@nospecialize(args::Tuple), @nospecialize(kw), value_type=nothing)
    if !isempty(kw)
        args = (args..., _chebfun_kwargs2args(kw)...)
    end

    # Return an empty CHEBFUN:
    if isempty(args) || _chebfun_isemptyop(args[1])
        return ChebFun()
    end

    if args[1] isa AbstractVector && all(x -> x isa Fun, args[1])
        # Construct a CHEBFUN from a cell array of FUN objects.
        #  Note, this is not affected by the input parser (see error message
        #  below) and must be _fast_ as it is done often.
        if length(args) > 1
            cheb_error("CHEBFUN:CHEBFUN:chebfun:nargin",
                       "Only one input is allowed when passing an array of FUNs.")
        end
        # Assign the cell to the .FUNS property:
        funs = Vector{Fun}(args[1])
        # Collect the domains together:
        dom = munique(reduce(vcat, [Float64.(vec(collect(get(fk, :domain)))) for fk in funs]))
        # Update values at breakpoints (first row of f.pointValues):
        return ChebFun(dom, funs, chebfun_getValuesAtBreakpoints(funs, dom), false)
    end

    # Parse inputs:
    op, dom, data, pref, flags = chebfun_parseInputs(args...)

    if flags.done
        # An update was performed. Exit gracefully:
        return nothing
    end

    if op isa ChebFun && mtrue(flags.trunc)
        # Deal with the particular case when we're asked to truncate a CHEBFUN:
        f = op
        storage_type = nothing
    else
        # Construct from function_handle, numeric, or string input:

        f, storage_type = _chebfun_construct_pieces(op, dom, data, pref, flags.doubleLength, value_type)

        # Remove unnecessary breaks (but not those that were given):
        index = findall(x -> !(x in dom), f.domain)
        if !isempty(index)
            f = merge(f, index, pref)
            storage_type === ComplexF64 && _chebfun_complex_storage!(f)
        end
    end

    if mtrue(flags.trunc)
        # Truncate the CHEBFUN to the required length:
        f = truncate(f, flags.trunc)
        storage_type === ComplexF64 && _chebfun_complex_storage!(f)
    end

    return f
end

"""
    ChebFun(op, args...)

Convenience alias for `chebfun(op, args...)` when `op` is a function or a
number.  (`ChebFun()` is the empty ChebFun.)
"""
ChebFun(@nospecialize(op::Union{Function,Number}), args...; kw...) = chebfun(op, args...; kw...)

# MATLAB `isempty(varargin{1})` for the first constructor argument.
_chebfun_isemptyop(op) = op === nothing || (op isa AbstractArray && isempty(op)) ||
    (op isa AbstractString && isempty(op)) || (op isa ChebFun && isempty(op)) ||
    (op isa Tuple && isempty(op))

# Translate Julia keyword arguments into MATLAB-style string arguments.
const _CHEBFUN_KWFLAGS = ("equi", "vectorize", "vectorise", "novectorcheck",
                          "doublelength", "turbo", "coeffs", "periodic", "trig")
function _chebfun_kwargs2args(kw)
    out = Any[]
    for (k, v) in kw
        s = String(k)
        ls = lowercase(s)
        if ls in _CHEBFUN_KWFLAGS
            # Flags: include the flag if the value is true.
            if v === true || (v isa AbstractString && lowercase(v) == "on")
                push!(out, s)
            end
        elseif ls in ("splitting", "resampling", "vectorcheck") && v isa Bool
            push!(out, s, v ? "on" : "off")
        elseif ls == "blowup" && v isa Bool
            push!(out, s, v ? "on" : "off")
        else
            push!(out, s, v)
        end
    end
    return out
end

# Flags returned by parseInputs (non-preferences that live beyond it).
mutable struct _ChebfunFlags
    done::Bool          # No construction needs to take place.
    doubleLength::Bool  # We will construct to double the length.
    trunc::Any          # We will truncate the result (false or the length).
end

# MATLAB strcmpi(a, s) for a possibly non-string a.
_chebfun_streq(a, s::AbstractString) =
    (a isa AbstractString || a isa Symbol) && lowercase(String(a)) == lowercase(s)
_chebfun_streq(a, ss::Tuple) = any(s -> _chebfun_streq(a, s), ss)
# MATLAB strncmpi(a, s, n).
_chebfun_strneq(a, s::AbstractString, n::Integer) =
    (a isa AbstractString || a isa Symbol) && length(String(a)) >= n && length(s) >= n &&
    lowercase(String(a)[1:n]) == lowercase(s[1:n])
_chebfun_ischar(a) = a isa AbstractString || a isa Symbol

# MATLAB isnumeric for parser arguments (Bool is "logical", not numeric).
# (An array with a non-numeric element type, e.g. Any[0, 1], is a MATLAB cell
# array, not numeric data.)
_chebfun_isnumeric(a) = (a isa Number && !(a isa Bool)) ||
    (a isa AbstractArray && (isempty(a) || (eltype(a) <: Number && !(eltype(a) <: Bool))))
_chebfun_isnumeric(::Nothing) = false

# Normalise a tech specification (Type, constructor function or string).
_chebfun_techtype(t) = _pref_techtype(t)

# Set a (possibly nested) field in the keywordPrefs MStruct.
function _chebfun_setkw!(kp::MStruct, sub::Symbol, name::Symbol, val)
    s = isfield(kp, sub) ? getproperty(kp, sub) : MStruct()
    setproperty!(s, name, val)
    setproperty!(kp, sub, s)
    return kp
end

"""
    op, dom, data, pref, flags = chebfun_parseInputs(op, args...)

Port of the private function `parseInputs` in @chebfun/chebfun.m.
"""
Base.@nospecializeinfer function chebfun_parseInputs(@nospecialize(op), @nospecialize(varargin...))
    # Non-preferences that need to live beyond parseInputs.
    flags = _ChebfunFlags(false, false, false)

    # Deal with string input options.
    if op isa AbstractString && startswith(op, "--")
        # An option has been passed to the constructor.
        if lowercase(op) == "--update"
            chebfun_update()
        elseif lowercase(op) == "--update-devel"
            chebfun_update("development")
        elseif lowercase(op) == "--version"
            println("Chebfun.jl ", _chebfun_version())
        else
            cheb_error("CHEBFUN:parseInputs:unknown", "Unknow command $(op).")
        end
        flags.done = true
        return op, Float64[], MStruct(), nothing, flags
    end

    # Initialize data output.
    data = MStruct(hscale = nothing, vscale = nothing, exponents = nothing, singType = nothing)

    args = Any[varargin...]

    # Take the default preference snapshot once, after parsing the overrides.
    pref = nothing

    # Try to parse out the domain which, if passed, is the second argument.
    domainWasPassed = false
    dom = Float64[]
    if !isempty(args)
        a = args[1]
        if a === nothing || (_chebfun_isnumeric(a) && a isa AbstractArray &&
                              (length(a) >= 2 || isempty(a))) ||
           (a isa Tuple && length(a) >= 2 && all(x -> x isa Real, a))
            dom = a === nothing ? Float64[] : Float64.(vec(collect(a)))
            popfirst!(args)
            domainWasPassed = true
        elseif _chebfun_isdomainobj(a)
            dom = Float64.(vec(collect(_chebfun_domaindouble(a))))
            popfirst!(args)
            domainWasPassed = true
        end
    end

    # A struct to hold any preferences supplied by keyword (name-value pair).
    keywordPrefs = MStruct()

    # Parse the remaining arguments.
    isPeriodic = false
    vectorize = false
    doVectorCheck = true

    _need2(a) = length(args) >= 2 || cheb_error("CHEBFUN:CHEBFUN:parseInputs:noPrefValue",
        "Value for '$(a)' preference was not supplied.")

    while !isempty(args)
        a = args[1]
        if a isa MStruct || a isa ChebfunPref
            # Preference object input.  (Struct inputs not tied to a keyword
            # are interpreted as preference objects.)
            if pref === nothing
                pref = chebfunpref(a)
                popfirst!(args)
            else
                cheb_error("CHEBFUN:CHEBFUN:parseInputs:twoPrefs",
                           "Multiple preference inputs are not allowed.")
            end
        elseif _chebfun_streq(a, "equi")
            # Enable FUNQUI when dealing with equispaced data.
            keywordPrefs.enableFunqui = true
            popfirst!(args)
        elseif _chebfun_streq(a, ("vectorize", "vectorise"))
            # Vectorize flag for function_handles.
            vectorize = true
            popfirst!(args)
        elseif _chebfun_streq(a, "novectorcheck")
            # Vector check for function_handles.
            doVectorCheck = false
            popfirst!(args)
        elseif _chebfun_streq(a, "vectorcheck")
            # Vector check for function_handles.
            _need2(a)
            doVectorCheck = _chebfun_streq(args[2], "on") || args[2] === true
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, "doublelength")
            # Construct Chebfun twice as long as usually would be constructed.
            flags.doubleLength = true
            popfirst!(args)
        elseif _chebfun_streq(a, "turbo")
            # "turbo" flag for constructing "turbocharged" chebfuns.
            _chebfun_setkw!(keywordPrefs, :techPrefs, :useTurbo, true)
            popfirst!(args)
        elseif _chebfun_streq(a, "coeffs") && _chebfun_isnumeric(op)
            # Hack to support construction from coefficients.
            op = Any[ValsCoeffs(nothing, floatmat(_chebfun_collect(op)))]
            popfirst!(args)
        elseif _chebfun_streq(a, "coeffs") && _chebfun_iscell(op)
            cheb_error("CHEBFUN:CHEBFUN:parseInputs:coeffcell",
                       "Cannot construct CHEBFUN from a cell array of coefficients.")
        elseif _chebfun_streq(a, ("periodic", "trig"))
            isPeriodic = true
            popfirst!(args)
        elseif _chebfun_strneq(a, "truncate", 5)
            # Set the local truncation option.
            _need2(a)
            flags.trunc = args[2]
            popfirst!(args); popfirst!(args)
            # We split when truncation is selected. TODO: Why?
            keywordPrefs.splitting = true
        elseif _chebfun_isnumeric(a) && length(a) == 1
            # g = chebfun(@(x) f(x), N)
            _chebfun_setkw!(keywordPrefs, :techPrefs, :fixedLength, a isa Number ? a : a[1])
            popfirst!(args)
        elseif _chebfun_streq(a, "splitting")
            _need2(a)
            v = args[2]
            if _chebfun_streq(v, "on") || v === true
                keywordPrefs.splitting = true
            elseif _chebfun_streq(v, "off") || v === false
                keywordPrefs.splitting = false
            else
                # Previously 'splitting', 1 would fail silently. See #2489.
                cheb_error("CHEBFUN:CHEBFUN:parseInputs:badSplitting",
                           "Invalid value for 'splitting' in Chebfun construction.\n" *
                           "Valid options are 'on' or 'off'.")
            end
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, "minsamples")
            # Translate "minsamples" --> "techPrefs.minSamples".
            _need2(a)
            _chebfun_setkw!(keywordPrefs, :techPrefs, :minSamples, args[2])
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, "blowup")
            _need2(a)
            v = args[2]
            if _chebfun_streq(v, "off") || v === false
                # If 'blowup' is 'off'.
                keywordPrefs.blowup = false
            else
                # If 'blowup' is not 'off', set the singTypes.  (NB:  These
                # cells really need to store a left and right singType for
                # each domain subinterval, but we may not know the domain yet,
                # so we store just one cell for now and replicate it later,
                # after we've figured out the domain.)
                if (_chebfun_isnumeric(v) && mtrue(v .== 1)) || _chebfun_streq(v, "on") ||
                   v === true
                    # Translate "blowup" and flag "1" --> "blowup" and "poles only".
                    keywordPrefs.blowup = true
                    data.singType = ["pole"]
                elseif _chebfun_isnumeric(v) && mtrue(v .== 2)
                    # Translate "blowup" and flag "2" --> "blowup" and
                    # "fractional singularity".
                    keywordPrefs.blowup = true
                    data.singType = ["sing"]
                else
                    cheb_error("CHEBFUN:CHEBFUN:parseInputs:badBlowupOption",
                               "Invalid value for 'blowup' option.")
                end
            end
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, "vscale")
            # Store vscale types.
            _need2(a)
            data.vscale = args[2]
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, "hscale")
            # Store vscale types.
            _need2(a)
            data.hscale = args[2]
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, "singType")
            # Store singularity types.
            _need2(a)
            st = args[2]
            data.singType = st isa Union{AbstractString,Symbol} ? [String(st)] :
                            (_isemptyval(st) ? nothing : String[String(s) for s in st])
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, ("exps", "exponents"))
            # Store exponents.
            _need2(a)
            data.exponents = _isemptyval(args[2]) ? nothing :
                             Float64.(vec(collect(args[2])))
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, "chebkind")
            # Translate "chebkind" and "kind" --> "tech.@chebtech".
            _need2(a)
            v = args[2]
            if (_chebfun_isnumeric(v) && mtrue(v .== 1)) || (_chebfun_ischar(v) && _chebfun_strneq(v, "1st", 1))
                keywordPrefs.tech = ChebTech1
            elseif (_chebfun_isnumeric(v) && mtrue(v .== 2)) || (_chebfun_ischar(v) && _chebfun_strneq(v, "2nd", 1))
                keywordPrefs.tech = ChebTech2
            else
                cheb_error("CHEBFUN:CHEBFUN:parseInputs:badChebkind",
                           "Invalid value for 'chebkind' option.")
            end
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, "resampling")
            # Translate "resampling" --> "techPrefs.refinementFunction".
            _need2(a)
            v = args[2]
            if _chebfun_streq(v, "on") || v === true
                _chebfun_setkw!(keywordPrefs, :techPrefs, :refinementFunction, "resampling")
            elseif _chebfun_streq(v, "off") || v === false
                _chebfun_setkw!(keywordPrefs, :techPrefs, :refinementFunction, "nested")
            else
                cheb_error("CHEBFUN:CHEBFUN:parseInputs:badResampling",
                           "Invalid value for 'resampling' option. Must be 'on' or 'off'.")
            end
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, "eps")
            # Translate "eps" --> "techPrefs.chebfuneps".
            _need2(a)
            _chebfun_setkw!(keywordPrefs, :techPrefs, :chebfuneps, args[2])
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, "maxdegree")
            # Translate "maxdegree" --> "techPrefs.maxLength".
            _need2(a)
            _chebfun_setkw!(keywordPrefs, :techPrefs, :maxLength, args[2])
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, ("splitLength", "splitdegree"))
            # Translate "splitdegree" --> "splitPrefs.splitLength".
            _need2(a)
            _chebfun_setkw!(keywordPrefs, :splitPrefs, :splitLength, args[2])
            popfirst!(args); popfirst!(args)
        elseif _chebfun_streq(a, "splitMaxLength")
            # Translate "splitMaxLength" --> "splitPrefs.splitMaxLength".
            _need2(a)
            _chebfun_setkw!(keywordPrefs, :splitPrefs, :splitMaxLength, args[2])
            popfirst!(args); popfirst!(args)
        elseif _chebfun_ischar(a)
            # Update these preferences:
            if length(args) < 2
                cheb_error("CHEBFUN:CHEBFUN:parseInputs:noPrefValue",
                           "Value for '$(a)' preference was not supplied.")
            end
            name = Symbol(a)
            val = args[2]
            if name === :tech
                val = _chebfun_techtype(val)
            elseif _chebfun_streq(val, "on")
                # (MATLAB treats the string 'on' as true in `if` tests.)
                val = true
            elseif _chebfun_streq(val, "off")
                # (In MATLAB `if 'off'` is also true; 'off' is taken to mean
                # false here.)
                val = false
            end
            val = _prefbool(name, val)    # MATLAB 0/1 for logical prefs
            setproperty!(keywordPrefs, name, val)
            popfirst!(args); popfirst!(args)
        else
            if _chebfun_isnumeric(a)
                cheb_error("CHEBFUN:CHEBFUN:parseInputs:badInputNumeric",
                           "Could not parse input argument sequence.\n" *
                           "(Perhaps the construction domain is not the second argument?)")
            else
                cheb_error("CHEBFUN:CHEBFUN:parseInputs:badInput",
                           "Could not parse input argument sequence.")
            end
        end
    end

    # Construction from equispaced data requires the number of points to be
    # specified
    if !_chebfun_isnumeric(op) && isfield(keywordPrefs, :enableFunqui) &&
       (!isfield(keywordPrefs, :techPrefs) ||
        (isfield(keywordPrefs, :techPrefs) && !isfield(keywordPrefs.techPrefs, :fixedLength)))
        cheb_error("CHEBFUN:CHEBFUN:parseInputs:equi",
                   "'equi' flag requires the number of points to be specified.")
    end

    # It doesn't make sense to construct from values and coeffs at the same
    # time.
    if _chebfun_iscell(op) && !isempty(op) && _chebfun_iscell1(op[1]) &&
       isfield(keywordPrefs, :tech) && !_isemptyval(keywordPrefs.tech)
        cheb_error("CHEBFUN:CHEBFUN:parseInputs:coeffschebkind",
                   " 'coeffs' and 'chebkind' should not be specified simultaneously.")
    end

    # Override preferences supplied via a preference object with those
    # supplied via keyword.
    if pref === nothing
        pref = chebfunpref(keywordPrefs)
    else
        pref = chebfunpref(pref, keywordPrefs)
    end

    # Use the domain of the chebfun that was passed if none was supplied.
    if !domainWasPassed || isempty(dom)
        if op isa ChebFun
            dom = [op.domain[1], op.domain[end]]
        else
            dom = Float64.(vec(collect(pref.domain)))
        end
    end
    numIntervals = length(dom) - 1

    # Error if 'doubleLength' and 'splitting on' are both passed:
    # This combination is not supported.
    if mtrue(pref.splitting) && flags.doubleLength
        cheb_error("CHEBFUN:CHEBFUN:parseInputs:doubleLengthSplitting",
                   "doubleLength not supported with splitting on.")
    end

    # Error if 'doubleLength' is used on a domain with breakpoints:
    # This combination is not supported.
    if length(dom) > 2 && flags.doubleLength
        cheb_error("CHEBFUN:CHEBFUN:parseInputs:doubleLengthBreakpoints",
                   "doubleLength not supported on domains with breakpoints.")
    end

    # Deal with the 'periodic' or 'trig' flag:
    if isPeriodic
        # Translate 'periodic' or 'trig'.
        pref.tech = TrigTech
        pref.splitting = false
        pref.enableFunqui = false
        if length(dom) > 2
            cheb_error("CHEBFUN:parseInputs:periodic",
                       "'periodic' or 'trig' option is only supported for smooth domains.")
        end
    end

    # Parse the OP (handle the vectorize flag, etc.).
    function parseOp(op)
        # Convert string input to function_handle:
        if op isa AbstractString
            op = chebfun_str2op(op)
        end
        if doVectorCheck && op isa VecOp
            op = _chebfun_vectorCheck(op, dom, vectorize)
        end
        if op isa ChebFun
            if op.isTransposed
                op = adjoint(op)
            end
            opc = op
            op = VecOp(x -> feval(opc, x))
        end
        if op isa Function && mtrue(pref.enableFunqui)
            fl = pref.techPrefs.fixedLength
            if !_isemptyval(fl) && !isnan(fl)
                x = linspace(dom[1], dom[end], Int(fl))
                op = evalop(op, x)
                pref.techPrefs.fixedLength = NaN
            end
        end
        # Numeric data (MATLAB numbers are doubles; vectors are columns):
        if _chebfun_isnumeric(op)
            op = floatmat(_chebfun_collect(op))
        end
        return op
    end
    if _chebfun_iscell(op)
        op = Any[parseOp(opk) for opk in op]
    else
        op = parseOp(op)
    end

    # Enable singularity detection if we have exponents or singTypes:
    if _cf_anynz(data.exponents) || !_isemptyval(data.singType)
        pref.blowup = true
    end
    # Sort out the singularity types:
    if !_isemptyval(data.singType) && length(data.singType) == 1
        singType = data.singType[1]
        data.singType = [singType for j in 1:2*numIntervals]
    elseif !_isemptyval(data.singType) && length(data.singType) != 2 * numIntervals
        # If the number of exponents supplied by user isn't equal to twice the
        # the number of the FUNs, throw an error message:
        cheb_error("CHEBFUN:CHEBFUN:parseInputs:badExponents",
                   "The number of the exponents is inappropriate.")
    end
    # Sort out the exponents:
    if !_isemptyval(data.exponents)
        exps = Float64.(vec(collect(data.exponents)))
        nExps = length(exps)
        if nExps == 1
            # If only one exponent is supplied, assume the exponent at other
            # breakpoints are exactly same.
            exps = exps[1] .* ones(2 * numIntervals)
        elseif nExps == 2
            # If the exponents are only supplied at endpoints of the entire
            # domain, then pad zeros at the interior breakpoints.
            exps = [exps[1]; zeros(2 * (numIntervals - 1)); exps[2]]
        elseif nExps == numIntervals + 1
            # If only one exponent is supplied for each interior breakpoint,
            # then we assume that the singularity take the same order on each
            # side.
            exps = exps[Int.(ceil.(collect(1:0.5:nExps-0.5)))]
        elseif nExps != 2 * numIntervals
            # The number of exponents supplied by user makes no sense.
            cheb_error("CHEBFUN:CHEBFUN:chebfun:parseInputs",
                       "Invalid length for vector of exponents.")
        end
        data.exponents = exps
    end

    # Ensure DOM is a double (i.e., not a domain object).
    dom = Float64.(vec(collect(dom)))

    return op, dom, data, pref, flags
end

# MATLAB iscell(op) for constructor inputs: a vector that is not numeric data.
_chebfun_iscell(op) = op isa AbstractVector && !(eltype(op) <: Number) && !_chebfun_isnumeric(op)
_chebfun_iscell(op::Tuple) = true
# iscell(op{1}): a nested cell, i.e. a {values, coeffs} pair.
_chebfun_iscell1(x) = x isa ValsCoeffs || _chebfun_iscell(x)

# Collect ranges / tuples of numbers (MATLAB numbers are doubles).
_chebfun_collect(x::Number) = float(x)
_chebfun_collect(x::AbstractArray) = collect(x)

# Domain objects (the @domain class is ported by the struct group; anything
# defining `_chebfun_isdomainobj` / `_chebfun_domaindouble` methods works).
_chebfun_isdomainobj(x) = false
_chebfun_domaindouble(x) = x

# Version string of the package.
function _chebfun_version()
    proj = joinpath(chebfunroot(), "Project.toml")
    v = "unknown"
    try
        for l in eachline(proj)
            m = match(r"^version\s*=\s*\"(.*)\"", l)
            m === nothing || (v = m.captures[1]; break)
        end
    catch
    end
    return v
end

# -------------------------------------------------------------- vectorCheck --
# Matrix size of a value returned by an op, as MATLAB would see it.
_vc_size(v::Number) = (1, 1)
_vc_size(v::AbstractVector) = (length(v), 1)
_vc_size(v::AbstractMatrix) = size(v)
_vc_size(v::Tuple) = (1, length(v))
_vc_size(v) = size(v)

# Call an op on a column of points (MATLAB op(y)).
_vc_call(op::VecOp, x::AbstractVector) = op.f(x)
# A MATLAB scalar is a 1x1 array: call a vectorised op with the scalar, or, if
# the op does not accept a scalar, with a 1-element vector.
function _vc_call(op::VecOp, x::Number)
    try
        return op.f(x)
    catch err
        err isa MethodError || rethrow()
        return op.f([x])
    end
end
_vc_call(op, x::AbstractVector) = evalop(op, x)
_vc_call(op, x::Number) = op(x)

"""
    _chebfun_vectorCheck(op, dom, vectorize)

Port of the subfunction `vectorCheck` of @chebfun/chebfun.m: try to determine
whether a vectorised op (`VecOp`) returns column output of the right size, and
wrap it if not.  (Plain Julia functions are always evaluated pointwise and do
not need this check.)
"""
Base.@nospecializeinfer function _chebfun_vectorCheck(@nospecialize(op), dom, vectorize)
    y = Float64[dom[1], dom[end]]

    # Make a slightly narrower domain to evaluate on. (Endpoints can be
    # tricky).  This used to be fixed at 0.01. But this can cause troubles at
    # very narrow domains, where 1.01*y(1) might actually be larger than
    # y(end)!
    y = y .+ [1.0, -1.0] .* (Base.diff(y)[1] / 200)

    if vectorize
        op = _chebfun_vec(op, y[1])
    end

    try
        # Evaluate a vector of (near the) endpoints
        v = _vc_call(op, y)

        # Get the size of the output:
        sv = _vc_size(v)
        sy = (length(y), 1)

        # Check the sizes:
        if sv[1] == sy[1]
            # Here things seem OK!

            # However, we may possibly be fooled if we have an array-valued
            # function whose number of columns equals the number of test
            # points(i.e., 2) or something unvectorized like sin(x)/x (no
            # dot). We choose one additional point as a final check:
            if sv[2] == sy[1]
                v = _vc_call(op, y[1:1])
                if _vc_size(v)[1] > 1
                    op0 = op
                    op = VecOp(x -> permutedims(_vc_mat(_vc_call(op0, x))))
                    cheb_warn("CHEBFUN:CHEBFUN:vectorCheck:transpose",
                              "Chebfun input should return a COLUMN array.\n" *
                              "Attempting to transpose.")
                elseif _vc_size(v)[2] != sv[2]
                    # It doesn't really matter what this error message is as
                    # it will be caught in the try-catch statement.
                    cheb_error("CHEBFUN:CHEBFUN:vectorCheck:numColumns",
                               "Number of columns increases with length(x).")
                end
            end

        elseif all(==(1), sv)
            # The operator always returns a scalar:
            op0 = op
            op = VecOp(x -> repeat(_vc_mat(_vc_call(op0, x)), length(x), 1))

        elseif any(==(sy[1]), sv)

            if true  # MATLAB: any(sv) == 1
                # We check to see if we have something like @(x) [1 1].
                v = _vc_call(op, y[1:1]) # Should evaluate to a scalar, unless array-valued.
                if _vc_size(v) == sv
                    # Scalar expand:
                    op0 = op
                    return VecOp(x -> repeat(_vc_mat(_vc_call(op0, x)), length(x), 1))
                end
            end

            if _vc_size(_vc_call(op, y))[1] > 1
                # Try and transpose:
                op0 = op
                op = VecOp(x -> permutedims(_vc_mat(_vc_call(op0, x))))
                cheb_warn("CHEBFUN:CHEBFUN:vectorCheck:transpose",
                          "Chebfun input should return a COLUMN array.\n" *
                          "Attempting to transpose.")
            else
                # Try and vectorize:
                op = _chebfun_vectorCheck(op, dom, true)
            end

        elseif any(==(1), sv)
            # The operator always returns a scalar:
            op0 = op
            op = VecOp(x -> repeat(_vc_mat(_vc_call(op0, x)), length(x), 1))

        end

    catch ME
        # The above didn't work. :(
        if vectorize
            # We've already tried vectorizing, so we've failed.
            rethrow(ME)
        else
            # Try vectorizing. (This is now done silently.)
            op = _chebfun_vectorCheck(op, dom, true)
        end
    end

    return op
end

_vc_mat(v::Number) = fill(v, 1, 1)
_vc_mat(v::AbstractVector) = reshape(v, :, 1)
_vc_mat(v::AbstractMatrix) = v
_vc_mat(v::Tuple) = reshape(collect(v), 1, :)

"""
    _chebfun_vec(op, y)

Port of the subfunction `vec` of @chebfun/chebfun.m: return an op that
evaluates `op` one point at a time (a loop wrapper).  `y` is a test point used
to determine whether `op` is array-valued.
"""
function _chebfun_vec(op, y)
    # Check to see if OP is array-valued:
    opy = _vc_call(op, y)
    # Evaluate OP at a single point (a 1x1 array for a vectorised op):
    f1 = xj -> _vc_call(op, xj)
    if any(>(1), _vc_size(opy))
        # Array-valued case:
        return VecOp(function (x)
            x = vec(collect(x))
            numCol = _vc_size(f1(x[1]))[2]
            numRow = length(x)
            v = zeros(numRow, numCol)
            for j in 1:numRow
                vj = _vc_mat(f1(x[j]))
                v = eltype(vj) <: Complex && !(eltype(v) <: Complex) ? complex(v) : v
                v[j, :] = vec(vj)
            end
            return v
        end)
    else
        # It's not array-valued. Use the scalar wrapper:
        return VecOp(function (x)
            v = zeros(size(x))
            for j in eachindex(x)
                vj = f1(x[j])
                vj = vj isa Number ? vj : vj[1]
                v = vj isa Complex && !(eltype(v) <: Complex) ? complex(v) : v
                v[j] = vj
            end
            return v
        end)
    end
end

# -------------------------------------------------------------- str2op -------
"""
    chebfun_str2op(str)

Port of the subfunction `str2op` of @chebfun/chebfun.m: convert a string input
to a number (`"pi"`, `"1"`, `"[1 2 3]"`) or to a function of its single
independent variable (`"sin(x)"`, `"exp(-t.^2)"`).  Only simple MATLAB
expressions that are also valid Julia expressions are supported (`1./x` is
accepted).  The resulting function is evaluated pointwise.
"""
function chebfun_str2op(op::AbstractString)
    expr = _str2op_parse(op)
    vars = String[]
    _str2op_symvar!(vars, expr, false)
    vars = sort(unique(vars))
    if isempty(vars)
        # str2num:
        sop = try
            Core.eval(_ChebfunStrOps, expr)
        catch
            nothing
        end
        if sop isa Number || sop isa AbstractArray{<:Number}
            return sop
        end
    end
    if length(vars) != 1
        cheb_error("CHEBFUN:CHEBFUN:str2op:indepvars",
                   "Incorrect number of independent variables in string input.")
    end
    v = Symbol(vars[1])
    fn = Core.eval(_ChebfunStrOps, :($v -> $expr))
    return x -> Base.invokelatest(fn, x)
end

function _str2op_parse(s::AbstractString)
    # MATLAB allows "1./x", "2.*x" (number followed by a dotted operator):
    t = replace(s, r"(\d)\.([*/\\^])" => s"\1 .\2")
    # MATLAB transpose operators are no-ops for pointwise evaluation:
    t = replace(t, ".'" => "")
    ex = try
        Meta.parse(t)
    catch
        cheb_error("CHEBFUN:CHEBFUN:str2op:parse", "Could not parse string input \"$(s)\".")
    end
    if ex isa Expr && ex.head in (:error, :incomplete)
        cheb_error("CHEBFUN:CHEBFUN:str2op:parse", "Could not parse string input \"$(s)\".")
    end
    return ex
end

# Constants known to MATLAB's symvar (not independent variables).
const _STR2OP_CONSTS = Set(["pi", "i", "j", "eps", "inf", "Inf", "nan", "NaN", "im",
                            "true", "false", "end"])

function _str2op_symvar!(vars, ex, incall::Bool)
    if ex isa Symbol
        s = String(ex)
        if !incall && !(s in _STR2OP_CONSTS) && !startswith(s, ".") &&
           Base.isidentifier(s)
            push!(vars, s)
        end
    elseif ex isa Expr
        if ex.head === :call
            # The function name is not a variable (unless it is an operator).
            _str2op_symvar!(vars, ex.args[1], true)
            for a in ex.args[2:end]
                _str2op_symvar!(vars, a, false)
            end
        elseif ex.head === :.
            # Broadcast call f.(x)
            _str2op_symvar!(vars, ex.args[1], true)
            for a in ex.args[2:end]
                _str2op_symvar!(vars, a, false)
            end
        else
            for a in ex.args
                _str2op_symvar!(vars, a, false)
            end
        end
    end
    return vars
end

"""Module in which string inputs (MATLAB expressions) are evaluated."""
module _ChebfunStrOps
import ..Chebfun1D
import ..Chebfun1D: AbstractChebfun, erfc, erfcx, fix, nextpow2
# The umbrella sets this binding when it loads.
global Chebfun::Module
const i = im
const j = im
const inf = Inf
const nan = NaN
const eps = 2.0^-52

# Base supplies functions with the same names and scalar semantics, such as
# sin, sec, csc, sign and abs. Use the port's MATLAB scalar helpers for names
# with different rounding, branch cuts or domain behavior.
for (name, scalar) in (
        (:sqrt, :msqrt), (:exp, :mexp), (:expm1, :mexpm1),
        (:log, :mlog), (:log1p, :mlog1p), (:log2, :mlog2), (:log10, :mlog10),
        (:reallog, :mreallog), (:tan, :mtan), (:cot, :_elementary_mcot),
        (:sinh, :msinh), (:cosh, :mcosh), (:tanh, :mtanh),
        (:sech, :_elementary_msech), (:csch, :_elementary_mcsch), (:coth, :_elementary_mcoth),
        (:asin, :masin), (:acos, :macos), (:atan, :matan), (:asec, :masec), (:acsc, :macsc),
        (:acot, :_elementary_macot), (:asinh, :masinh), (:acosh, :macosh), (:atanh, :matanh),
        (:asech, :masech), (:acsch, :_elementary_macsch), (:acoth, :macoth),
        (:asind, :_elementary_masind), (:acosd, :_elementary_macosd),
        (:atand, :_elementary_matand), (:asecd, :_elementary_masecd),
        (:acscd, :_elementary_macscd), (:acotd, :_elementary_macotd),
        (:erf, :merf), (:erfinv, :merfinv), (:erfcinv, :merfcinv), (:gamma, :mgamma),
        (:round, :mround))
    @eval begin
        $name(x) = Chebfun1D.$scalar(x)
        $name(x::AbstractChebfun, args...) = Chebfun1D.$name(x, args...)
    end
end

round(x::Number, n::Real) = Chebfun1D.mround(x, Int(n))
mod(x::Real, y::Real) = Chebfun1D.mmod(x, y)
mod(x, y) = Chebfun1D.mod(x, y)
rem(x::Real, y::Real) = Chebfun1D.mrem(x, y)
rem(x, y) = Chebfun1D.rem(x, y)
atan(y, x) = Chebfun1D.atan(y, x)
atan2(y::Real, x::Real) = atan(y, x)
atan2(y, x, args...) = Chebfun1D.atan2(y, x, args...)
atan2d(y::Real, x::Real) = rad2deg(atan(y, x))
atan2d(y, x, args...) = Chebfun1D.atan2d(y, x, args...)
hypot(x::Number, y::Number) = Chebfun1D.mhypot(x, y)
hypot(args...) = Chebfun1D.hypot(args...)

power(x, n, args...) = Chebfun1D.mpower(x, n, args...)
pow2(x::Number) = Chebfun1D.mpower(2, x)
pow2(x::AbstractChebfun) = Chebfun1D.pow2(x)
pow2(x, n) = x .* Chebfun1D.mpower(2, n)
realsqrt(x::Real) = Chebfun1D.sqrt(float(x))
realsqrt(x::AbstractChebfun) = Chebfun1D.realsqrt(x)
function realpow(x::Real, y::Real)
    z = power(x, y)
    z isa Real || throw(DomainError((x, y), "realpow requires a real result"))
    return z
end
realpow(x, y) = Chebfun1D.realpow(x, y)

# Real nth roots, including negative bases for odd integer orders.
_odd_order(n::Real) = abs(rem(n, 2)) == 1
function nthroot(x::Real, n::Real)
    if x < 0 && !_odd_order(n)
        throw(DomainError((x, n), "a negative base requires an odd integer order"))
    end
    n == 3 && return cbrt(float(x))
    return copysign(power(abs(x), inv(float(n))), x)
end
function nthroot(x::AbstractChebfun, n::Real)
    isreal(x) || throw(DomainError(x, "nthroot requires a real base"))
    if _odd_order(n)
        return sign(x) .* power(abs(x), inv(float(n)))
    end
    minimum(x) < 0 && throw(DomainError(n, "a negative base requires an odd integer order"))
    return power(x, inv(float(n)))
end

gammaln(x::Real) = Chebfun1D.loggamma(float(x))
heaviside(x::Real) = (sign(x) + 1) / 2
heaviside(x::AbstractChebfun) = Chebfun1D.heaviside(x)
unwrap(x::Number, args...) = x
unwrap(x::AbstractChebfun, args...) = Chebfun1D.unwrap(x, args...)
nchoosek(n::Real, k::Real) = Float64(binomial(BigInt(n), BigInt(k)))
nchoosek(n, k, args...) = Chebfun1D.nchoosek(n, k, args...)

for (name, scalar, scaled) in ((:besselj, :mbesselj, :besseljx), (:bessely, :mbessely, :besselyx),
                               (:besseli, :mbesseli, :besselix), (:besselk, :mbesselk, :besselkx))
    @eval begin
        function $name(nu, x::Number, scale = 0)
            scale == 0 && return Chebfun1D.$scalar(nu, x)
            x = x isa Real && x < 0 ? complex(float(x)) : float(x)
            return Chebfun1D.$scaled(nu, x)
        end
        $name(nu::AbstractArray, x::Number, scale = 0) = $name.(nu, x, scale)
        $name(nu, x::AbstractChebfun, args...) = Chebfun1D.$name(nu, x, args...)
    end
end

besselh(nu, x::Number) = besselh(nu, 1, x)
function besselh(nu, k::Real, x::Number, scale = 0)
    scale == 0 && return Chebfun1D.mbesselh(nu, Int(k), x)
    return Chebfun1D.besselhx(nu, Int(k), complex(float(x)))
end
besselh(nu::AbstractArray, k::Real, x::Number, scale = 0) = besselh.(nu, k, x, scale)
besselh(nu, x::AbstractChebfun, args...) = Chebfun1D.besselh(nu, x, args...)
besselh(nu, k::Real, x::AbstractChebfun, args...) = Chebfun1D.besselh(nu, Int(k), x, args...)

airy(x::Number) = Chebfun1D.mairy(x)
function airy(k::Real, x::Number, scale = 0)
    scale == 0 && return Chebfun1D.mairy(Int(k), x)
    scaled = (Chebfun1D.airyaix, Chebfun1D.airyaiprimex, Chebfun1D.airybix, Chebfun1D.airybiprimex)
    z = float(x)
    if (k == 0 || k == 1) && z isa Real && z < 0
        z = complex(z)
    end
    return scaled[Int(k) + 1](z)
end
airy(x::AbstractChebfun) = Chebfun1D.airy(x)
airy(k::Real, x::AbstractChebfun, args...) = Chebfun1D.airy(Int(k), x, args...)

ellipj(u::Real, m::Real, args...) = first(Chebfun1D.mellipj(u, m, args...))
ellipj(u, m, args...) = Chebfun1D.ellipj(u, m, args...)
ellipke(m::Real, args...) = first(Chebfun1D.mellipke(m, args...))
ellipke(m::AbstractChebfun, args...) = Chebfun1D.ellipke(m, args...)
end
