# Port of @deltafun: constructor and static methods.
#   deltafun.m (constructor + parseDataInputs), make.m, cleanColumns.m,
#   cleanRows.m, mergeColumns.m, mergeDeltas.m, numIntersect.m,
#   zeroDeltaFun.m, simplifyDeltas.m, sameDeltaLocs.m, transferDeltas.m,
#   anyDelta.m, isdelta.m, removeDeltas.m
#
# Conventions (see DESIGN.md):
#   * `deltaMag` is an M x N Matrix (row r = (r-1)-th derivative of delta),
#     `deltaLoc` a Vector of length N (MATLAB 1 x N row).
#   * MATLAB static methods `deltafun.foo(args)` are `deltafun_foo(args)`;
#     `foo(DeltaFun, args)` is provided as an alias.
#   * MATLAB `[]` -> `nothing` or an empty array.

# Helpers ---------------------------------------------------------------------

# Is `op` "empty" in the MATLAB sense (isempty(op))?
_df_isemptyop(op) = op === nothing || (op isa AbstractArray && isempty(op)) ||
                    (op isa AbstractString && isempty(op)) ||
                    ((op isa Fun || op isa OneFun) && isempty(op))

# Delta magnitudes as a matrix (MATLAB [] -> 0 x 0).
_df_mag(A) = A === nothing ? zeros(0, 0) : floatmat(A)
# Delta locations as a Vector{Float64} (MATLAB row vector).
_df_loc(v) = v === nothing ? Float64[] : Float64.(vec([v;]))

# MATLAB `isa(x, 'double')` for the arithmetic methods.
const _DFNum = Union{Number,AbstractArray{<:Number}}

# MATLAB data struct input (struct, [] or nothing) -> fresh MStruct.
function _df_data(data)
    if data === nothing || (data isa AbstractArray && isempty(data))
        return MStruct()
    elseif data isa MStruct
        return copy(data)
    elseif data isa NamedTuple
        return MStruct(; pairs(data)...)
    elseif data isa AbstractDict
        return MStruct(data)
    end
    cheb_error("CHEBFUN:DELTAFUN:deltafun:data", "DATA must be a struct (MStruct).")
end

# The `pref` argument: [] / nothing -> current defaults, otherwise a copy.
_df_pref(pref) = (pref === nothing || (pref isa AbstractArray && isempty(pref))) ?
                 chebfunpref() : chebfunpref(pref)

# ----------------------------------------------------------- constructor -----
"""
    deltafun(op=nothing, data=nothing, pref=nothing)

Port of the MATLAB `deltafun` constructor.

* `deltafun()` (or an empty `op`) returns an empty `DeltaFun`.
* `deltafun(funPart, data)` with `funPart` a `ClassicFun` and `data` an
  `MStruct` with fields `deltaMag` (M x N magnitudes; row k holds the
  (k-1)-th derivative of the delta functions) and `deltaLoc` (N locations).
* `deltafun(op, data, pref)` with any other `op` first calls
  `classicfun_constructor(op, data, pref)` to build the funPart; fields of
  `data` other than `deltaMag`/`deltaLoc` (e.g. `domain`) are passed on.
* `deltafun(f::DeltaFun, ...)` returns `f`.

`data` may also be `nothing`/`[]` (no delta functions).  The delta functions
are simplified (`simplifyDeltas`) after construction.
"""
function deltafun(op = nothing, data = nothing, pref = nothing)
    # Parse inputs.
    if _df_isemptyop(op)
        return DeltaFun()
    end
    data = _df_data(data)
    pref = _df_pref(pref)
    data = _deltafun_parseDataInputs(data, pref)

    # Given a DELTAFUN, return it.
    op isa DeltaFun && return op

    # Assemble the funPart.
    if !(op isa ClassicFun)
        op = classicfun_constructor(op, data, pref)
    end
    obj = DeltaFun(op, zeros(0, 0), Float64[])

    # If there is no delta function information, we're done.
    if _isemptyval(data.deltaMag) || _isemptyval(data.deltaLoc)
        if xor(_isemptyval(data.deltaMag), _isemptyval(data.deltaLoc))
            cheb_warn("CHEBFUN:DELTAFUN:inconsistentData",
                      "Inconsistent deltaLoc and deltaMag.")
        end
        return obj
    end

    # Make sure location is a row vector.
    dl = data.deltaLoc
    if dl isa AbstractMatrix && minimum(size(dl)) > 1
        cheb_error("CHEBFUN:DELTAFUN:deltafun:dim", "deltaLoc should be a vector.")
    end
    deltaLoc = _df_loc(dl)
    deltaMag = _df_mag(data.deltaMag)

    # Check sizes:
    if size(deltaMag, 2) != length(deltaLoc)
        cheb_error("CHEBFUN:DELTAFUN:deltafun:dim",
                   "Impulse matrix (deltaMag) should have the same number" *
                   " of columns as locations (deltaLoc).")
    end

    # Locations of delta functions should be within the domain:
    if !isempty(deltaLoc) && !isempty(obj.funPart)
        dom = obj.funPart.domain
        if maximum(deltaLoc) > dom[2] || minimum(deltaLoc) < dom[1]
            cheb_error("CHEBFUN:DELTAFUN:deltafun:domain",
                       "Location of a delta fun is outside the domain.")
        end
    end

    # All checks done, assign inputs to the current object:
    obj.deltaMag = deltaMag
    obj.deltaLoc = deltaLoc

    # Simplify to merge redundant delta functions:
    out = simplifyDeltas(obj, pref)
    if !(out isa DeltaFun)
        out = deltafun(out)
    end
    return out
end

"""Port of the private parseDataInputs in @deltafun/deltafun.m."""
function _deltafun_parseDataInputs(data::MStruct, pref)
    if !isfield(data, :deltaMag) || _isemptyval(data.deltaMag)
        data.deltaMag = zeros(0, 0)
    end
    if !isfield(data, :deltaLoc) || _isemptyval(data.deltaLoc)
        data.deltaLoc = Float64[]
    end
    return data
end

"""Port of @deltafun/make.m (constructor shortcut)."""
make(::Type{DeltaFun}, args...) = deltafun(args...)
make(::DeltaFun, args...) = deltafun(args...)

"""Port of the isPeriodicTech method in @deltafun/deltafun.m."""
isPeriodicTech(f::DeltaFun) = isPeriodicTech(f.funPart)

# ---------------------------------------------------------- static methods ---
"""
    A, v = deltafun_cleanColumns(A, v, pref=nothing)

Port of `deltafun.cleanColumns`: remove the columns of `A` whose entries are
all below `pref.deltaPrefs.deltaTol` together with the corresponding entries
of the location vector `v`.
"""
function deltafun_cleanColumns(A, v, pref = nothing)
    # Get the tolerance:
    pref = _df_pref(pref)
    deltaTol = pref.deltaPrefs.deltaTol
    A = _df_mag(A)

    # Check sizes:
    m = size(A, 2)
    if length(v) != m || (v isa AbstractMatrix && size(v, 1) > 1)
        cheb_error("CHEBFUN:DELTAFUN:cleanColumns:cleanColumns",
                   "Number of columns of A should equal the length of the vector v.")
    end
    v = _df_loc(v)

    # Loop over the columns:
    keep = trues(m)
    for k in 1:m
        col = abs.(view(A, :, k))
        if !isempty(col) && mmaximum(col) < deltaTol
            keep[k] = false
        end
    end
    return A[:, keep], v[keep]
end

"""
    A = deltafun_cleanRows(A, pref=nothing)

Port of `deltafun.cleanRows`: remove trailing rows of `A` whose entries are
all below the delta tolerance.  (As in MATLAB, where the test is
`nargin < 3`, the `pref` argument is ignored and the default
`chebfunpref().deltaPrefs.deltaTol` is always used.)
"""
function deltafun_cleanRows(A, pref = nothing)
    A = _df_mag(A)
    isempty(A) && return A

    # Get the tolerance (MATLAB: `if nargin < 3 || isempty(pref)`, so the
    # default preferences are always used):
    pref = chebfunpref()
    deltaTol = pref.deltaPrefs.deltaTol

    # Remove trivial rows:
    n = size(A, 1)
    while n > 0 && mmaximum(abs.(A[n, :])) < deltaTol
        n -= 1
    end
    return A[1:n, :]
end

"""
    A, v, I = deltafun_mergeColumns(A, v, pref=nothing)

Port of `deltafun.mergeColumns`: sort `v`, permute the columns of `A`
accordingly and merge (add) columns whose locations in `v` are equal or
relatively closer than `pref.deltaPrefs.proximityTol`.  `I` contains the
indices where duplication existed.
"""
function deltafun_mergeColumns(A, v, pref = nothing)
    # Get the tolerance:
    pref = _df_pref(pref)
    tol = pref.deltaPrefs.proximityTol
    A = _df_mag(A)

    m = size(A, 2)
    if length(v) != m || (v isa AbstractMatrix && size(v, 1) > 1)
        cheb_error("CHEBFUN:DELTAFUN:mergeColumns:mergeColumns",
                   "Number of columns of A should be equal to the length of the vector v.")
    end
    v = _df_loc(v)

    # Make sure the input is sorted:
    idx = msortperm(v)
    v = v[idx]
    A = A[:, idx]
    I = Int[]

    # Columns are kept in a vector so that merging/removal mirrors MATLAB.
    cols = [A[:, k] for k in 1:m]
    j = 2
    for k in 2:m
        # Duplication scenarios.

        # If two entries are equal to zero:
        p = (v[j] == 0 && v[j-1] == 0)
        # Or if one of them is zero and the other close to zero or if both
        # are close to zero:
        if all(abs.(v[j-1:j]) .< 10 * eps())
            p = p | true
        end

        # Or if they are very close:
        vcMax = mmaximum(abs.([v[j], v[j-1]]))
        p = p | (abs(v[j] - v[j-1]) / vcMax < tol)

        # If there is a duplicate:
        if p
            # Merge the two columns:
            cols[j-1] = cols[j-1] + cols[j]
            # Remove the copied column of A and the location in v:
            deleteat!(cols, j)
            deleteat!(v, j)
            push!(I, k)
        else
            j += 1
        end
    end
    nrows = size(A, 1)
    T = eltype(A)
    A = zeros(T, nrows, length(cols))
    for k in eachindex(cols)
        A[:, k] = cols[k]
    end
    return floatmat(A), v, I
end

"""
    D, w = deltafun_mergeDeltas(A, u, B, v)

Port of `deltafun.mergeDeltas`: concatenate the delta functions (A at
locations u, B at locations v), merge the ones at (numerically) equal
locations and remove trivial columns and trailing rows.
"""
function deltafun_mergeDeltas(A, u, B, v)
    A = _df_mag(A)
    B = _df_mag(B)
    u = _df_loc(u)
    v = _df_loc(v)

    # Get the sizes of both matrices:
    szA = size(A)
    szB = size(B)

    # Trivial cases:
    if any(==(0), szA) && any(==(0), szB)
        return zeros(0, 0), Float64[]
    elseif any(==(0), szA)
        return B, v
    elseif any(==(0), szB)
        return A, u
    end

    # Both matrices are non empty, get the difference of rows:
    d = szA[1] - szB[1]
    if d >= 0
        # A has more rows, expand B:
        B = [B; zeros(d, szB[2])]
    else
        # B has more rows, expand A:
        A = [A; zeros(-d, szA[2])]
    end

    # Concatenate:
    D = [A B]
    w = [u; v]

    # If w has duplicate locations, merge them:
    D, w = deltafun_mergeColumns(D, w)
    # If a column in D is entirely zero, remove it:
    D, w = deltafun_cleanColumns(D, w)
    # If there are trivial trailing rows, remove them:
    D = deltafun_cleanRows(D)
    return D, w
end

"""
    x, idxV, idxW = deltafun_numIntersect(V, W, tol=proximityTol)

Port of `deltafun.numIntersect`: intersection of V and W with a relative
tolerance (not necessarily unique elements).
"""
function deltafun_numIntersect(V, W, tol = nothing)
    if _isemptyval(tol)
        pref = chebfunpref()
        tol = pref.deltaPrefs.proximityTol
    end

    # Make sure V and W are vectors
    V = V === nothing ? Float64[] : vec([V;])
    W = W === nothing ? Float64[] : vec([W;])

    x = eltype(V)[]
    idxV = Int[]
    idxW = Int[]
    for i in eachindex(V)
        absVi = abs(V[i])
        for j in eachindex(W)
            absWj = abs(W[j])
            if V[i] == W[j]     # Also handles when both are zero.
                # If they are exactly equal:
                push!(x, V[i]); push!(idxV, i); push!(idxW, j)
            elseif abs(V[i] - W[j]) / max(absWj, absVi) < tol
                # If they are numerically equal:
                push!(x, V[i]); push!(idxV, i); push!(idxW, j)
            end
        end
    end
    return x, idxV, idxW
end

"""
    s = deltafun_zeroDeltaFun(domain=chebfunpref().domain)

Port of `deltafun.zeroDeltaFun`: a DeltaFun without delta functions whose
funPart is the zero fun on `domain`.
"""
function deltafun_zeroDeltaFun(domain = nothing)
    if domain === nothing
        pref = chebfunpref()
        domain = pref.domain
    end
    # Create a zero fun on the domain:
    f = fun_constructor(0, MStruct(domain = domain))
    # Create a zero DELTAFUN object:
    return deltafun(f, nothing, nothing)
end

# Static-method aliases: deltafun.foo(...) -> foo(DeltaFun, ...).
for _fn in (:cleanColumns, :cleanRows, :mergeColumns, :mergeDeltas, :numIntersect,
            :zeroDeltaFun)
    @eval $_fn(::Type{DeltaFun}, args...) = $(Symbol(:deltafun_, _fn))(args...)
end

# ------------------------------------------------------------ simplifyDeltas --
"""
    f = simplifyDeltas(f::DeltaFun, pref=nothing)

Port of @deltafun/simplifyDeltas.m.  Merge delta functions at (numerically)
equal locations, remove trivial columns and trailing rows of `deltaMag`.
If no delta functions remain, the funPart (a `ClassicFun`) is returned.
`pref` may be a `ChebfunPref` or a number (used as `deltaTol`).
"""
function simplifyDeltas(f::DeltaFun, pref = nothing)
    if pref === nothing || (pref isa AbstractArray && isempty(pref))
        pref = chebfunpref()
    elseif pref isa Union{ChebfunPref,MStruct}
        pref = chebfunpref(pref)
    else
        # Something other than a chebfunpref structure is passed. Assume it is
        # a tolerance:
        deltaTol = pref
        pref = chebfunpref()
        pref.deltaPrefs.deltaTol = deltaTol
    end

    deltaLoc = f.deltaLoc
    deltaMag = f.deltaMag

    # Merge columns if locations of delta function are almost equal:
    deltaMag, deltaLoc = deltafun_mergeColumns(deltaMag, deltaLoc, pref)

    # Remove columns which are entirely below tolerance:
    deltaMag, deltaLoc = deltafun_cleanColumns(deltaMag, deltaLoc, pref)

    # Remove ending rows of zeros:
    deltaMag = deltafun_cleanRows(deltaMag, pref)

    # If any of these is empty, return just the funPart:
    if isempty(deltaLoc) || isempty(deltaMag)
        # (MATLAB returns `[]` for an empty funPart; we return an empty
        # DeltaFun so that `isempty` etc. keep working.)
        return f.funPart === nothing ? DeltaFun() : f.funPart
    end

    # Assign back:
    f = copy(f)
    f.deltaLoc = deltaLoc
    f.deltaMag = deltaMag
    return f
end

# -------------------------------------------------------------- sameDeltaLocs --
"""
    idx1 = sameDeltaLocs(f, g, tol=proximityTol)
    idx1, idx2 = sameDeltaLocs(f, g, tol; nargout=2)

Port of @deltafun/sameDeltaLocs.m: logical vectors marking the delta
function locations of `f` (and `g`) that are shared with `g` (and `f`).
"""
function sameDeltaLocs(f::DeltaFun, g::DeltaFun, tol = nothing; nargout::Int = 1)
    # Deal with the empty cases:
    if isempty(f) || isempty(g)
        return nargout == 2 ? (Bool[], Bool[]) : Bool[]
    end

    # Get preferences:
    if tol === nothing
        pref = chebfunpref()
        tol = pref.deltaPrefs.proximityTol
    end

    # Initialize variables:
    loc1 = f.deltaLoc
    idx1 = falses(length(loc1))
    loc2 = g.deltaLoc
    idx2 = falses(length(loc2))

    # Loop and compare locations:
    for i in eachindex(loc1)
        for j in eachindex(loc2)
            # If both entries are equal to zero:
            p = (loc1[i] == 0) && (loc2[j] == 0)
            # Or if they are very close to each other:
            maxLoc = mmaximum(abs.([loc1[i], loc2[j]]))
            p = p | (abs(loc1[i] - loc2[j]) / maxLoc < tol)
            if p
                # Mark the indices:
                idx1[i] = true
                idx2[j] = true
            end
        end
    end

    idx1 = collect(Bool, idx1)
    idx2 = collect(Bool, idx2)
    return nargout == 2 ? (idx1, idx2) : idx1
end

# ------------------------------------------------------------- transferDeltas --
"""
    f, g = transferDeltas(f::DeltaFun, g::Fun)

Port of @deltafun/transferDeltas.m: transfer a delta function of `f` located
at the right end of its domain to `g` (which must start where `f` ends).
"""
function transferDeltas(f::DeltaFun, g::Fun)
    # If F doesn't have delta functions, return:
    isempty(f.deltaLoc) && return f, g

    # Get the tolerance:
    pref = chebfunpref()
    tol = pref.deltaPrefs.proximityTol

    # Get the domains:
    dom = f.domain
    b = dom[end]
    dom = g.domain
    c = dom[1]

    # If the domains are not contiguous, return:
    abs(c - b) > tol && return f, g

    # If F doesn't have a delta function at the right end point, return:
    abs(f.deltaLoc[end] - c) > tol && return f, g

    # F does have a delta function at the right end point, transfer it to G:

    # Copy the delta function and remove it from F:
    f = copy(f)
    deltaRight = f.deltaMag[:, end:end]
    f.deltaMag = f.deltaMag[:, 1:end-1]
    f.deltaLoc = f.deltaLoc[1:end-1]

    # Transfer it to G:
    if g isa DeltaFun
        g = copy(g)
        gMag, gLoc = deltafun_mergeDeltas(deltaRight, c, g.deltaMag, g.deltaLoc)
        g.deltaMag = gMag
        g.deltaLoc = gLoc
    else
        g = deltafun(g, MStruct(deltaMag = deltaRight, deltaLoc = c))
    end
    f = simplifyDeltas(f)
    return f, g
end

# ------------------------------------------------------------------ queries ---
"""
    anyDelta(f::DeltaFun)

Port of @deltafun/anyDelta.m: true if `f` has a delta function with magnitude
above `chebfunpref().deltaPrefs.deltaTol`.
"""
function anyDelta(f::DeltaFun)
    isempty(f) && return false
    # Get tolerance for deltas:
    pref = chebfunpref()
    deltaTol = pref.deltaPrefs.deltaTol
    # Check if f has no or only below tolerance delta functions.
    return any(x -> abs(x) > deltaTol, f.deltaMag)
end

"""Port of @deltafun/isdelta.m (always true)."""
isdelta(f::DeltaFun) = true

"""Port of @deltafun/removeDeltas.m: return the funPart."""
removeDeltas(f::DeltaFun) = f.funPart
