# Port of @chebfun/roots.m

"""
    r = roots(F::ChebFun, options...)

Roots of a CHEBFUN in its domain of definition.  By default, roots are
returned at jumps in `F` which pass through zero, and if `F` is identically
zero on a part of its domain, then a single root is returned at the midpoint.
Each of these behaviours can be modified using the optional (string) inputs:

* `roots(F, "nojump")` prevents ROOTS from returning points where F changes
  sign due to a jump discontinuity.
* `roots(F, "nozerofun")` prevents ROOTS from returning a zero at the
  midpoint of the domain of F when F is identically zero.
* `roots(F, "norecursion")` deactivates the recursion procedure used to
  compute roots.
* `roots(F, "all")` returns the roots of all the FUN objects representing the
  smooth pieces of F (by default this disables recursion, i.e. it is equivalent
  to `roots(F, "all", "norecursion")`).
* `roots(F, "complex")` returns the real and complex roots of the FUN objects
  that are determined to be non-spurious (equivalent to
  `roots(F, "complex", "recursion")`).
* Other flags: "zerofun", "jump", "breaks", "nobreaks", "qz",
  "recursion"/"recurse", "norecursion"/"norecurse".

For a scalar-valued `F` the result is a `Vector`; for array-valued `F` or a
quasimatrix it is a `Matrix` with one column per column of `F`, padded with
`NaN`.
"""
function roots(F::AbstractChebfun, varargin...)
    # Deal with the trivial empty case:
    if _calc_isempty(F)
        return Float64[]
    end

    rootsPref = _roots_parseInputs(F, varargin...)

    # Loops over the columns:
    cols = _calc_cols(F)
    r = [_roots_columnRoots(f, rootsPref) for f in cols]

    # Pad with NaNs for quasimatrices:
    if length(cols) > 1
        l = [size(rk, 1) for rk in r]
        ml = maximum(l)
        for k in eachindex(cols)
            r[k] = [r[k]; fill(NaN, ml - l[k], size(r[k], 2))]
        end
    end

    r = reduce(hcat, r)                     # cell2mat
    return size(r, 2) == 1 ? vec(r) : r
end

function _roots_columnRoots(f::ChebFun, rootsPref)
    # Set horizontal and vertical scales:
    hs = hscale(f)
    vs = _calc_vscale(f)
    htol = 100 * eps() * hs
    vtol = eps() * vs
    dom = f.domain

    # Initialise vector to store roots:
    numCols = size(f.funs[1], 2)
    NaNRow = fill(NaN, 1, numCols)
    r = copy(NaNRow)

    # Zero pointValues are roots.
    index = abs.(f.pointValues[1, :]) .< vs * eps()
    if any(index)
        # Left pointValues is zero: (or sufficiently close)
        r[1, index] .= dom[1]
    end

    funs = f.funs
    numFuns = length(funs)
    for k in 1:numFuns
        ## Roots within the subdomains:
        # Get the roots of the current fun:
        rk = roots(funs[k], rootsPref)
        rk = rk isa AbstractVector ? reshape(collect(rk), :, 1) : collect(rk)
        rk = Matrix{promote_type(eltype(rk), Float64)}(rk)
        # Trim out roots that are repeated on either side of the breakpoint:
        if !isempty(r)
            # NOTE: Here we use the fact that MAX() ignores NaN values!
            mx = mmaximum(r; dims = 1)
            rk[abs.(mx .- rk) .< htol] .= NaN
        end
        # Append new roots to r:
        r = [r; rk]

        ## Look for roots at next breakpoint:
        index = falses(numCols)
        if rootsPref.breakRoot
            index = abs.(f.pointValues[k+1, :]) .< vtol    # Include if zero pointValues
        end
        if rootsPref.jumpRoot && k < numFuns                # Or a change in sign in a jump
            right = narrowreal(rowmat(rval(funs[k])))
            left = narrowreal(rowmat(lval(funs[k+1])))
            index = index .| vec(right .* left .<= 0)
        end
        if !isempty(r)                                      # But not if already a root!
            mx = mmaximum(r; dims = 1)
            index = index .& .!vec(abs.(mx .- dom[k+1]) .< htol)
        end
        rk = Matrix{eltype(r)}(NaNRow)
        rk[1, index] .= dom[k+1]
        # Append new roots to r:
        r = [r; rk]
    end

    # Remove unnecessary NaNs:
    r = _roots_sortcols(r)                  # Sort will place NaNs in the final rows.
    keep = [!all(isnan, view(r, i, :)) for i in axes(r, 1)]
    r = r[keep, :]                          # Remove rows which contain only NaNs.
    return r
end

# MATLAB sort(r, 1): each column ascending, NaNs last; a complex matrix is
# sorted by abs (then angle) in every column.
function _roots_sortcols(r::AbstractMatrix)
    out = similar(r)
    cplx = eltype(r) <: Complex && any(x -> imag(x) != 0, r)
    for j in axes(r, 2)
        c = r[:, j]
        if cplx
            p = sortperm(collect(zip(abs.(c), angle.(c))); alg = MergeSort)
        else
            p = sortperm(real.(c); alg = MergeSort)
        end
        out[:, j] = c[p]
    end
    return out
end

# Parse the preferences.  See documentation in ROOTS().
function _roots_parseInputs(f, varargin...)
    # Defaults:
    rootsPref = MStruct(all = false, recurse = true, prune = false, zeroFun = true,
                        jumpRoot = true, breakRoot = true, qz = false, filter = nothing)

    if !all(isreal, _calc_cols(f))
        # 'jumpRoots' only makes sense for real-valued functions, so disable it:
        rootsPref.jumpRoot = false
    end

    # Parse the inputs:
    recurseHasBeenSet = false
    for arg in varargin
        _calc_isstr(arg) || cheb_error("CHEBFUN:CHEBFUN:roots:parseInputs:UnknownOption",
                                       "Unknown option in ROOTS.")
        argin = _calc_str(arg)
        if argin == "all"
            rootsPref.all = true
            rootsPref.prune = false
            if !recurseHasBeenSet
                rootsPref.recurse = false
            end
        elseif argin == "complex"
            rootsPref.prune = true
            rootsPref.all = true
        elseif argin == "zerofun"
            rootsPref.zeroFun = true
        elseif argin == "nozerofun"
            rootsPref.zeroFun = false
        elseif argin == "jump"
            rootsPref.jumpRoot = true
        elseif argin == "nojump"
            rootsPref.jumpRoot = false
        elseif argin == "breaks"
            rootsPref.breakRoot = true
        elseif argin == "nobreaks"
            rootsPref.breakRoot = false
        elseif argin == "qz"
            rootsPref.qz = true
        elseif argin in ("recursion", "recurse")
            rootsPref.recurse = true
            recurseHasBeenSet = true
        elseif argin in ("norecursion", "norecurse")
            rootsPref.recurse = false
        else
            cheb_error("CHEBFUN:CHEBFUN:roots:parseInputs:UnknownOption",
                       "Unknown option in ROOTS.")
        end
    end
    return rootsPref
end
