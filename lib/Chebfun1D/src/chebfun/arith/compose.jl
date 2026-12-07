# Port of @chebfun/compose.m.

"""
    compose(f, op)
    compose(f, op, g)
    compose(f, op, pref)  /  compose(f, op, g, pref)
    compose(f, g::ChebFun)

Port of @chebfun/compose.m: composition of CHEBFUN objects.

* `compose(f, op)` returns a CHEBFUN representing `op(f)` (`op` is a scalar
  Julia function applied elementwise, or a `VecOp`).
* `compose(f, op, g)` returns `op(f, g)` for CHEBFUNs `f` and `g` with
  compatible domains and dimensions.
* `compose(f, g)` with `g` a CHEBFUN returns `g(f)`; the range of `f` must be
  contained in the domain of `g`.  Breakpoints of `g` are mapped to
  breakpoints of the result.
* A trailing `pref` (ChebfunPref) sets the preferences.

Each piece is composed at the FUN level; if that is not happy and splitting
is on, the piece is reconstructed with the CHEBFUN constructor (which may
introduce new breakpoints).  If the locations of required breakpoints are
known in advance, they should be applied to `f`/`g` with `restrict` first.

(The MATLAB CHEBFUN2/CHEBFUN3 branches belong to the chebfun2/chebfun3
components.)
"""
function compose(f::AbstractChebfun, op, g = nothing, pref = nothing)
    # Parse inputs:
    opIsBinary = false
    if g !== nothing && _arith_ispref(g) && pref === nothing
        # compose(f, op, pref)
        pref = chebfunpref(g)
        g = nothing
    elseif !_arith_isempty(g)
        # compose(f, op, g) / compose(f, op, g, pref)
        opIsBinary = true
    else
        g = nothing
    end
    pref = _arith_pref(pref)

    # There is nothing to do for an empty chebfun!
    if isempty(f)
        return f
    end

    if op isa AbstractChebfun
        # Call composeTwoChebfuns if OP is a CHEBFUN object:
        g = op
        if numColumns(f) > 1 && numColumns(g) > 1
            cheb_error("CHEBFUN:CHEBFUN:compose:trans",
                       "Cannot compose two array-valued CHEBFUN objects.")
        end
        if f isa ChebFun && g isa ChebFun
            # Array-valued CHEBFUN case:
            return _compose_composeTwoChebfuns(f, g, pref)
        end
        # QUASIMATRIX case:
        fc = cheb2cell(f)
        gc = cheb2cell(g)
        if length(fc) > 1
            return _arith_fromcols([_compose_composeTwoChebfuns(fc[k], gc[1], pref) for k in eachindex(fc)])
        else
            return _arith_fromcols([_compose_composeTwoChebfuns(fc[1], gc[k], pref) for k in eachindex(gc)])
        end
    elseif opIsBinary
        # Binary composition:
        dimCheck(f, g)
        if f isa ChebFun && g isa ChebFun
            return _compose_columnCompose(f, op, g, pref, true)
        end
        fc = cheb2cell(f)
        gc = cheb2cell(g)
        return _arith_fromcols([_compose_columnCompose(fc[k], op, gc[k], pref, true) for k in eachindex(fc)])
    else
        # Unary composition:
        if f isa ChebFun
            return _compose_columnCompose(f, op, nothing, pref, false)
        end
        fc = cheb2cell(f)
        return _arith_fromcols([_compose_columnCompose(fc[k], op, nothing, pref, false) for k in eachindex(fc)])
    end
end

# MATLAB feval(op, V) for a matrix of values V (op applied elementwise or
# called on the whole array if it is a VecOp).
# A fit can retain complex storage for real values. Give legacy callbacks
# real arguments at breakpoints and when splitting resamples a piece.
_compose_evalvals(op, V::AbstractMatrix) = floatmat(applyelem(op, narrowreal(V)))
_compose_evalvals(op, V::AbstractMatrix, W::AbstractMatrix) =
    floatmat(applyelem(op, narrowreal(V), narrowreal(W)))

# A name for op in warning messages (MATLAB func2str).
_compose_opname(op) = try
    string(op)
catch
    ""
end

function _compose_columnCompose(f::ChebFun, op, g, pref, opIsBinary)
    pref = chebfunpref(pref)

    ## Initialise:
    if opIsBinary
        # Call OVERLAP() if we are composing two CHEBFUN inputs with a binary op:
        f, g = overlap(f, g)
        pointValues = _compose_evalvals(op, f.pointValues, g.pointValues)
    else
        pointValues = _compose_evalvals(op, f.pointValues)
    end
    newPointValues = pointValues[1:1, :]

    # Number of piecewise intervals in f:
    numInts = length(f.domain) - 1

    # Initialise storage for the output FUN cell:
    newFuns = Fun[]

    # Initialise new domain vector:
    newDom = [f.domain[1]]

    if pref.splitting
        # Set the maximum length (i.e., number of sample points for CHEBTECH):
        pref.techPrefs.maxLength = pref.splitPrefs.splitLength
    end

    if numInts > 1
        # Force extrapolation if there are multiple pieces:
        pref.extrapolate = true
    end

    # Make sure that the tech preference is set correctly.
    pref.tech = get(f.funs[1], :tech)

    ## Loop through each interval:
    for k in 1:numInts
        # Attempt to generate FUN objects using FUN/COMPOSE().
        if g === nothing
            newFun = compose(f.funs[k], op, nothing, nothing, pref)
        else
            newFun = compose(f.funs[k], op, g.funs[k], nothing, pref)
        end
        isHappy = get(newFun, :ishappy)

        if isHappy || !pref.splitting
            # If we're happy or not allowed to split, this will do.
            if !isHappy
                # Throw a warning if we're not happy:
                str = _compose_opname(op)
                str = isempty(str) ? "" : "with function $str"
                cheb_warn("CHEBFUN:CHEBFUN:compose:resolve",
                          "Composition $str not resolved using $(length(newFun)) points. Have you tried 'splitting on'?")
            end
            # Store new FUN, ends and pointValues:
            push!(newFuns, newFun)
            push!(newDom, f.domain[k+1])
            newPointValues = vcat(newPointValues, pointValues[k+1:k+1, :])
        else
            # If not happy and splitting is on, get a CHEBFUN for that subinterval:
            domk = f.domain[k:k+1]
            if opIsBinary
                ff, gg = f, g
                newChebfun = chebfun(VecOp(x -> _compose_evalvals(op, _arith_fevalmat(ff, x), _arith_fevalmat(gg, x))),
                                     domk, pref)
            else
                ff = f
                newChebfun = chebfun(VecOp(x -> _compose_evalvals(op, _arith_fevalmat(ff, x))), domk, pref)
            end
            if !ishappy(newChebfun)
                # Throw a warning if we're not happy:
                str = _compose_opname(op)
                str = isempty(str) ? "" : "with function $str"
                cheb_warn("CHEBFUN:CHEBFUN:compose:resolve",
                          "Composition $str not resolved using $(length(newChebfun)), points.")
            end
            # Store new FUN objects, ends and pointValues:
            append!(newFuns, newChebfun.funs)
            append!(newDom, newChebfun.domain[2:end])
            newPointValues = vcat(newPointValues, newChebfun.pointValues[2:end-1, :],
                                  pointValues[k+1:k+1, :])
        end
    end

    ## Prepare output:
    f = copy(f)
    f.funs = newFuns
    f.domain = newDom
    f.pointValues = newPointValues
    return f
end

function _compose_composeTwoChebfuns(f::ChebFun, g::ChebFun, pref)
    # Deal with the trivial empty case:
    if isempty(f) || isempty(g)
        return ChebFun()
    end

    ## ERROR CHECKING:
    if xor(f.isTransposed, g.isTransposed)
        cheb_error("CHEBFUN:CHEBFUN:compose:composeTwoChebfuns:trans",
                   "Cannot compose a row CHEBFUN with a column CHEBFUN.")
    end
    isTransposed = f.isTransposed
    if isTransposed
        # Make everything a column CHEBFUN for now:
        f = transpose(f)
        g = transpose(g)
    end

    # f must be a real-valued function:
    if !isreal(f)
        cheb_warn("CHEBFUN:CHEBFUN:compose:composeTwoChebfuns:complex",
                  "F should be real valued to construct G(F).\nResults may be inaccurate if G is not a polynomial.")
        warning_off("CHEBFUN:CHEBFUN:compose:composeTwoChebfuns:complex")
    else
        # Set a tolerance:
        # (MATLAB max(vscale(f), vscale(g)) is elementwise; for array-valued
        # inputs the largest entry is used.)
        tol = 1000 * eps() * maximum(mmax.(rowmat(vscale(f)), rowmat(vscale(g))))
        hsf = hscale(f)
        # Find the range of F:
        mmF = minandmax(f)[1]
        minF = minimum(mmF)
        maxF = maximum(mmF)
        # Range of f must be in the domain of g:
        if g.domain[1] > minF + tol * hsf || g.domain[end] < maxF - tol * hsf
            cheb_error("CHEBFUN:CHEBFUN:compose:domain",
                       @sprintf("Range of F, [%g, %g], must be in the domain of G, [%g, %g].",
                                minF, maxF, g.domain[1], g.domain[end]))
        end
    end

    if isdelta(f) || isdelta(g)
        cheb_warn("CHEBFUN:CHEBFUN:compose:composeTwoChebfuns:deltas",
                  "Composition ignores delta functions. Results may not make any sense.")
    end

    ## Locate breakpoints in G:
    # If g has breakpoints, find the corresponding x-points in the domain of f:
    if length(g.domain) > 2
        newDom = copy(f.domain)
        gDom = g.domain[2:end-1]
        for k in eachindex(gDom)
            r = roots(minus(f, gDom[k]))
            newDom = [newDom; vec(r)]
        end
        newDom = chebfun_tolUnique(sort(newDom))
        # Restrict f to the new domain:
        f = restrict(f, newDom)
    end

    ## Call COMPOSE():
    gg = g
    h = compose(f, VecOp(x -> feval(gg, x)), pref)

    # Fix impulse values:
    h.pointValues = feval(g, narrowreal(feval(f, h.domain)))

    if isTransposed
        h = transpose(h)
    end
    return h
end
