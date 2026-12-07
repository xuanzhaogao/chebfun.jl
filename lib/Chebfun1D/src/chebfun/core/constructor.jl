import ChebfunCore: _ChebtechLegacySampler, _ChebtechWiden, _ChebtechInitialStorage, _chebtech_initial_storage!

# Port of @chebfun/constructor.m (the private static method chebfun.constructor)
# with its subfunctions constructorNoSplit, constructorSplit, getFun and
# getSingInfo.

"""
    funs, ends = chebfun_constructor(op, dom, data, pref)

Port of the private static method `chebfun.constructor`: constructs the
piecewise components ("FUNS") used by a CHEBFUN to represent `op` on the
interval `dom`.  `op` is a function (pointwise), a `VecOp`, numeric data, a
`ValsCoeffs`, or a vector of these (MATLAB cell array) with one element per
interval of `dom`.

If `pref.splitting` is true and `op` is a function, the constructor adaptively
introduces additional breakpoints, returned in `ends`.

`data` (an MStruct) may contain `exponents` and `singType` (populated by
`chebfun_parseInputs`), and `vscale`; `hscale` and `vscale` are set here
before the FUN constructor is called.
"""
Base.@nospecializeinfer function chebfun_constructor(@nospecialize(op), dom, data, pref)
    data = data === nothing ? MStruct() : copy(data)
    dom = Float64.(vec(collect(dom)))
    for k in (:exponents, :singType, :vscale)
        isfield(data, k) || setproperty!(data, k, nothing)
    end

    # Initial setup:
    numIntervals = length(dom) - 1

    # Initialise hscale and vscale:
    data.hscale = mnorm(dom, Inf)
    if isinf(data.hscale)
        data.hscale = 1.0
    end
    if _isemptyval(data.vscale)
        data.vscale = 0.0
    end

    # Sanity check:
    if _chebfun_iscell(op) && length(op) != numIntervals
        cheb_error("CHEBFUN:CHEBFUN:constructor:cellInput",
                   "Number of cell elements in OP must match the number of " *
                   "intervals in DOMAIN.")
    end

    # Construct the FUNs.
    if mtrue(pref.splitting)
        # Defer edge detection and split retries until splitting is enabled.
        return Base.inferencebarrier(_constructor_constructorSplit)(op, dom, data, pref)::Tuple{Vector{Fun},Vector{Float64}}
    else
        return _constructor_constructorNoSplit(op, dom, data, pref)
    end
end

# Select the floating-point type once for the smooth bounded construction.
# A failed real attempt is replayed from its original domain and preferences.
Base.@nospecializeinfer function _chebfun_construct_pieces(@nospecialize(op), dom, data, pref,
                                                           double_length, value_type)
    smooth = op isa Function && all(isfinite, dom) && !mtrue(pref.blowup) &&
        !mtrue(pref.enableFunqui) && pref.tech in (ChebTech1, ChebTech2) && pref.techPrefs.useTurbo === false
    if !smooth
        value_type === nothing || throw(ArgumentError("fixed element type requires a smooth bounded Chebyshev fit"))
        return _chebfun_piece_attempt(op, dom, data, pref, double_length, nothing)
    end
    inferred_type = _chebfun_sample_type(op)
    T = value_type === nothing ? inferred_type : value_type
    detect_complex = T !== ComplexF64 && inferred_type !== Float64
    strict_shape = value_type !== nothing
    if strict_shape
        op = op isa VecOp ? _chebfun_check_batch_layout(op) : _chebfun_check_point_layout(op)
    end
    try
        return _chebfun_piece_attempt(op, dom, data, pref, double_length, T, detect_complex, strict_shape)
    catch err
        err isa _ChebtechWiden && T !== ComplexF64 || rethrow()
        value_type === nothing ||
            throw(InexactError(:chebfun, Float64, err.value))
        return _chebfun_piece_attempt(op, dom, data, pref, double_length, ComplexF64, false, strict_shape)
    end
end

function _chebfun_check_point_layout(op)
    layout = Ref{Union{Nothing,Tuple{},Int,Tuple{Int},Tuple{Int,Int}}}(nothing)
    return x -> begin
        value = op(x)
        shape = if value isa Number
            ()
        elseif value isa Tuple
            length(value)
        elseif value isa AbstractVecOrMat
            size(value)
        else
            throw(DimensionMismatch("expected a number, tuple, vector, or matrix from the callback"))
        end
        previous = layout[]
        if previous === nothing
            layout[] = shape
        elseif shape !== previous
            throw(DimensionMismatch("the callback changed the sample layout"))
        end
        return value
    end
end

function _chebfun_check_batch_layout(op::VecOp)
    layout = Ref(-1)
    return VecOp(x -> begin
        batch = op(x)
        rank = batch isa AbstractMatrix ? 2 : batch isa Union{Number,AbstractVector} ? 1 : 0
        if layout[] == -1
            layout[] = rank
        end
        rank > 0 && rank == layout[] ||
            throw(DimensionMismatch("the callback changed the sample layout"))
        return batch
    end)
end

Base.@nospecializeinfer @noinline function _chebfun_sample_type(@nospecialize(op))
    typ = op isa VecOp ? Base.promote_op(op.f, Vector{Float64}) : Base.promote_op(op, Float64)
    typ === Union{} && return nothing
    element = if typ <: AbstractArray
        eltype(typ)
    elseif typ <: Tuple && isconcretetype(typ)
        promote_type(fieldtypes(typ)...)
    else
        typ
    end
    element === Union{} && return nothing
    element <: Complex && return ComplexF64
    element <: Real && return Float64
    return nothing
end

Base.@nospecializeinfer function _chebfun_piece_attempt(@nospecialize(op), dom, data, pref,
                                                         double_length, storage_type,
                                                         detect_complex=false, strict_shape=false)
    selected_type = storage_type === nothing && detect_complex ?
        _ChebtechInitialStorage(nothing) : storage_type
    if selected_type !== nothing
        data = copy(data)
        data._chebfun_value_type = selected_type
        data._chebfun_detect_complex = detect_complex
        data._chebfun_strict_shape = strict_shape
    end
    funs, ends = chebfun_constructor(op, dom, data, pref)
    if double_length
        # A fixed length is mutually exclusive with splitting. Keep the
        # caller's preferences available if the entire fit must be retried.
        pref = chebfunpref(pref)
        pref.techPrefs.fixedLength = 2 * length(funs[1]) - 1
        funs, ends = chebfun_constructor(op, dom, data, pref)
    end
    # Copies of the legacy constructor data share the initial type selection.
    if selected_type isa _ChebtechInitialStorage
        storage_type = selected_type[]
        detect_complex = storage_type !== ComplexF64
    end
    vals = chebfun_getValuesAtBreakpoints(funs, ends, op; detect_complex, strict_shape, storage_type)
    storage_type === Float64 && eltype(vals) <: Complex && throw(_ChebtechWiden(first(vals)))
    f = ChebFun(ends, funs, vals, false)
    if storage_type === ComplexF64
        if strict_shape
            setfield!(f, :pointValues, Matrix{ComplexF64}(vals))
            _chebfun_complex_storage!(f)
        else
            # Match the legacy storage of each piece independently.
            for piece in f.funs
                onefun = (piece::BndFun).onefun::Union{ChebTech1,ChebTech2}
                setfield!(onefun, :coeffs, narrowreal(onefun.coeffs))
            end
        end
    end
    return f
end

# Legacy constructors and setters can narrow all-real complex data.
function _chebfun_complex_storage!(f::ChebFun)
    values = f.pointValues
    if values isa Matrix{Float64}
        setfield!(f, :pointValues, Matrix{ComplexF64}(values))
    end
    for piece in f.funs
        onefun = (piece::BndFun).onefun::Union{ChebTech1,ChebTech2}
        coeffs = onefun.coeffs
        if coeffs isa Matrix{Float64}
            setfield!(onefun, :coeffs, Matrix{ComplexF64}(coeffs))
        end
    end
    return f
end

# ------------------------------------------------------------ SPLITTING OFF --
Base.@nospecializeinfer function _constructor_constructorNoSplit(@nospecialize(op), domain, data, pref)
    # In 'OFF' mode, seek only one piece with length < maxLength.

    # Initial setup:
    numIntervals = length(domain) - 1
    ends = domain

    # Initialise the FUN array:
    funs = Vector{Fun}(undef, numIntervals)

    # We only want to throw the warning 'CHEBFUN:constructor:notResolved' once:
    warningThrown = false

    singDetect = mtrue(pref.blowup)
    exps = data.exponents
    singTypes = data.singType

    # Loop over the intervals:
    for k in 1:numIntervals
        endsk = ends[k:k+1]
        # Unwrap if OP is a cell:
        opk = _chebfun_iscell(op) ? op[k] : op

        if singDetect
            # Extract the exponents for this interval:
            if !_isemptyval(exps)
                data.exponents = exps[2k-1:2k]
            end
            # Replace the information for the singularity type in the
            # preference:
            if !_isemptyval(singTypes) && !(singTypes isa AbstractString)
                data.singType = singTypes[2k-1:2k]
            end
        end

        # Call GETFUN() (which calls FUN.CONSTRUCTOR()):
        funs[k], ishappy, data.vscale = _constructor_getFun(opk, endsk, data, pref)

        # Warn if unhappy (as we're unable to split the domain to improve):
        if !ishappy && !warningThrown
            if pref.tech === TrigTech
                str = "a non-trig representation"
            else
                str = "'splitting on'"
            end
            cheb_warn("CHEBFUN:CHEBFUN:constructor:notResolved",
                      "Function not resolved using $(pref.techPrefs.maxLength) pts." *
                      " Have you tried " * str * "?")
            warningThrown = true
        end
    end

    return funs, ends
end

# ------------------------------------------------------------- SPLITTING ON --
Base.@nospecializeinfer function _constructor_constructorSplit(@nospecialize(op), dom, data, pref)
    # In 'ON' mode, seek only many pieces with total length < maxlength.
    pref = chebfunpref(pref)   # (value semantics: pref is modified below)
    op = _chebfun_iscell(op) ? Any[op...] : op

    # Initial setup:
    numIntervals = length(dom) - 1
    ends = copy(dom)

    # Set the maximum length (i.e., number of sample points for CHEBTECH):
    pref.techPrefs.maxLength = pref.splitPrefs.splitLength

    # We extrapolate when splitting so that we can construct functions like
    # chebfun(@sign,[-1 1]), which otherwise would not be happy at x = 0.
    pref.techPrefs.extrapolate = true

    # Initialise the FUN array:
    funs = Vector{Fun}(undef, numIntervals)
    # Initialise happiness:
    ishappy = trues(numIntervals)

    singDetect = mtrue(pref.blowup)
    exps = data.exponents
    singTypes = data.singType

    # Try to get one smooth piece for the entire domain before splitting:
    for k in 1:numIntervals
        # Unwrap if OP is a cell:
        opk = _chebfun_iscell(op) ? op[k] : op

        if singDetect
            # Extract the singularity information for this interval:
            data = _constructor_getSingInfo(exps, singTypes, 2k-1:2k, data)
        end

        funs[k], ishappy[k], data.vscale = _constructor_getFun(opk, ends[k:k+1], data, pref)

        # For the case where vscale is Inf due to blowup in the interior of
        # the domain:
        if any(isinf, data.vscale)
            # An infinite vscale doesn't help us at all, but ruin the
            # consequential constructions at the lower levels:
            data.vscale = 0.0
        end
    end
    sad = .!ishappy

    # MAIN LOOP. If the above didn't work, enter main loop and start
    # splitting.  (Note that at least one new breakpoint will be introduced).
    while any(sad)
        # If a FUN is sad in a subinterval, split this subinterval.

        # Choose a subinterval to improve:
        # New choice = the largest sad interval:
        diffEnds = Base.diff(ends)
        diffEnds[.!sad] .= 0
        k = argmax(diffEnds)

        # Ends of this subinterval:
        a = ends[k]
        b = ends[k+1]

        # Unwrap if OP is a cell:
        opk = _chebfun_iscell(op) ? op[k] : op

        # Look for an edge:
        edge = fun_detectEdge(funs[k], opk, data.hscale, data.vscale, pref)

        if singDetect
            # Update singularity info:
            if !_isemptyval(exps)
                exps = [exps[1:2k-1]; zeros(2); exps[2k:end]]
            end
            if !_isemptyval(singTypes)
                singTypes = [singTypes[1:2k-1]; singTypes[2k-1]; singTypes[2k];
                             singTypes[2k:end]]
            end
        end

        if singDetect
            # Extract the singularity information for this interval:
            data = _constructor_getSingInfo(exps, singTypes, 2k-1:2k, data)
        end

        # Try to obtain happy child FUN objects on each new subinterval:
        childLeft, happyLeft, data.vscale = _constructor_getFun(opk, [a, edge], data, pref)

        if singDetect
            # Extract the singularity information for this interval:
            data = _constructor_getSingInfo(exps, singTypes, 2k+1:2k+2, data)
        end

        childRight, happyRight, data.vscale = _constructor_getFun(opk, [edge, b], data, pref)

        # Check for happiness/sadness:
        sad = [sad[1:k-1]; !happyLeft; !happyRight; sad[k+1:end]]

        # Insert new pieces in to existing funs:
        funs = Fun[funs[1:k-1]; childLeft; childRight; funs[k+1:end]]
        ends = [ends[1:k]; edge; ends[k+1:end]]

        # If a cell was given, we must store pieces on new intervals:
        if _chebfun_iscell(op)
            op = Any[op[1:k]; Any[opk]; op[k+1:end]]
        end

        # Fail if too many points are required:
        len = sum(length, funs)
        if len > pref.splitPrefs.splitMaxLength
            cheb_warn("CHEBFUN:CHEBFUN:constructor:funNotResolved",
                      "Function not resolved using $(len) pts.")
            return funs, ends
        end
    end

    return funs, ends
end

# ------------------------------------------------------------------ GETFUN ---
Base.@nospecializeinfer function _constructor_getFun(@nospecialize(op), dom, data, pref)
    # Call the FUN constructor.

    # If the interval is very small then skip adaptation and treat OP as a
    # constant:
    if dom[2] - dom[1] < 4 * 1e-14 * data.hscale && !isnumeric_op(op) && !(op isa ValsCoeffs)
        sampler = _ChebtechLegacySampler(op, data)
        op = sampler([(dom[1] + dom[2]) / 2])
        _chebtech_initial_storage!(data, op, sampler.value_type)
        if sampler.strict_shape && size(op, 1) != 1
            throw(DimensionMismatch("expected one row from the midpoint callback"))
        end
    end

    # Bolt domain information onto the data structure.
    data = copy(data)
    data.domain = Float64.(collect(dom))

    # Call the FUN constructor:
    g = fun_constructor(op, data, pref)::Fun

    # See if the construction was happy:
    ishappy = get(g, :ishappy)::Bool

    # Update the vertical scale:
    if ishappy
        vscale = mmaximum([vec(collect(data.vscale)); vec(collect(get(g, :vscale)))])
    else
        vscale = data.vscale
    end

    return g, ishappy, vscale
end

# ------------------------------------------------------------- GETSINGINFO ---
function _constructor_getSingInfo(exps, singTypes, kk, data)
    # Place information about the singularity type in the data structure.
    if !_isemptyval(exps)
        data.exponents = exps[kk]
    end
    if !_isemptyval(singTypes)
        data.singType = singTypes[kk]
    end
    return data
end
