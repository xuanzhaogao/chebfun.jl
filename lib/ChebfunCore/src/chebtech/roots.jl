# Roots and extrema of @chebtech: roots, minandmax, max, min,
# extractBoundaryRoots, isdecay (ported from @chebtech/*.m).

"""
    r = roots(f::ChebTech, options...)

Port of @chebtech/roots.m: roots of `f` in [-1, 1] by recursive subdivision
and the colleague matrix.  Options (MATLAB name/value pairs, or an MStruct
`rootsPref` as first option):

* "all", 0/1     -- return all roots (also complex / outside [-1, 1])
* "complex", 0/1 -- same as "prune", 1, "all", 1
* "recurse", 0/1 -- subdivide until degree < 50 (default 1)
* "prune", 0/1   -- prune spurious complex roots ("all" and no recursion)
* "zeroFun", 0/1 -- return 0 for the zero function (default 1)
* "qz", 0/1      -- use the colleague pencil and the QZ algorithm
* "filter", fun  -- `fun(r, f)` filters the sorted roots

Returns a Vector for scalar-valued `f`; for array-valued `f` a Matrix whose
columns (padded with NaN) are the roots of the columns of `f`.
"""
function roots(f::ChebTech, varargin...)
    isempty(f) && return Float64[]
    c = f.coeffs
    if isempty(varargin)
        coeffs = narrowreal(c)
        if coeffs isa Matrix{Float64}
            return _chebtech_default_roots(typeof(f), coeffs)
        end
    end
    if size(c, 2) == 1
        return _roots_scalar(f, varargin...)
    end
    g = mat2cell(f)
    r = [_roots_scalar(g[j], varargin...) for j in axes(c, 2)]
    T = any(x -> eltype(x) <: Complex, r) ? ComplexF64 : Float64
    return _chebtech_pad_roots(r, T)
end

function _chebtech_pad_roots(r, ::Type{T}) where {T}
    out = fill(T(NaN), maximum(length, r), length(r))
    for j in eachindex(r)
        out[1:length(r[j]), j] = r[j]
    end
    return out
end

_rootsopt(v) = v isa Bool ? v : (v isa Number ? v != 0 : v)

function _roots_scalar(f::ChebTech, varargin...)
    # Default preferences:
    rootsPref = MStruct(all = false, recurse = true, prune = false, zeroFun = true,
                        qz = false, filter = nothing)
    args = collect(Any, varargin)
    if !isempty(args) && args[1] isa MStruct
        rootsPref = mergestructs(rootsPref, args[1])
        popfirst!(args)
    end
    # Filter out the arguments:
    j = 1
    while j < length(args)
        name = args[j] isa Union{AbstractString,Symbol} ? lowercase(String(args[j])) : ""
        if name == "complex" && _rootsopt(args[j+1]) == true
            rootsPref.prune = true
            rootsPref.all = true
            j += 2
        elseif name == "all"
            rootsPref.all = _rootsopt(args[j+1])
            # (MATLAB forgets to increment j here, which would loop forever.)
            j += 2
        elseif name == "recurse"
            rootsPref.recurse = _rootsopt(args[j+1])
            j += 2
        elseif name == "prune"
            rootsPref.prune = _rootsopt(args[j+1])
            j += 2
        elseif name == "zerofun"
            rootsPref.zeroFun = _rootsopt(args[j+1])
            j += 2
        elseif name == "qz"
            rootsPref.qz = _rootsopt(args[j+1])
            j += 2
        elseif name == "filter"
            rootsPref.filter = args[j+1]
            j += 2
        else
            j += 1
        end
    end

    # Trivial case for f constant:
    if length(f) == 1
        if f.coeffs[1] == 0 && mtrue(rootsPref.zeroFun)
            return [0.0]
        else
            return Float64[]
        end
    end

    # Real polynomials use the real colleague algorithm and filter arguments.
    f = _chebtech_legacy_real(f)
    # Get scaled coefficients for the recursive call:
    c = vec(f.coeffs ./ vscale(f))

    # Call the recursive rootsunit function:
    r = _roots_main(c, 100 * eps(), rootsPref)

    # Try to filter out spurious roots:
    if !_isemptyval(rootsPref.filter)
        r = msort(r)
        r = rootsPref.filter(r, f)  # Optional user-supplied legacy filter.
    end

    # Prune the roots, if required:
    if mtrue(rootsPref.prune) && !mtrue(rootsPref.recurse)
        rho = mpower(sqrt(eps()), -1 / length(f))
        rho_roots = abs.(r .+ msqrt.(r .^ 2 .- 1))
        rho_roots[rho_roots .< 1] = 1 ./ rho_roots[rho_roots .< 1]
        return r[rho_roots .<= rho]
    end
    return r
end

# Keep the legacy option parser outside the recursive worker.
struct _ChebtechRootOptions{All}
    recurse::Bool
    prune::Bool
    zero_fun::Bool
    qz::Bool
end

const _CHEBTECH_REAL_ROOTS = _ChebtechRootOptions{false}(true, false, true, false)

function _roots_main(c::AbstractVector, htol, pref::MStruct)
    options = _ChebtechRootOptions{mtrue(pref.all)}(
        mtrue(pref.recurse), mtrue(pref.prune), mtrue(pref.zeroFun),
        isfield(pref, :qz) && mtrue(pref.qz))
    return _roots_main(c, htol, options)
end

function _chebtech_real_roots(c, scale)
    isempty(c) && return Float64[]
    length(c) == 1 && return iszero(c[1]) ? [0.0] : Float64[]
    T = promote_type(eltype(c), Float64)
    normalized = T.(c) ./ scale
    return _roots_main(normalized, 100 * eps(), _CHEBTECH_REAL_ROOTS)::Vector{Float64}
end

function _chebtech_default_roots(tech, c::AbstractVector{Float64})
    scale = length(c) <= 1 ? 1.0 : mmaximum(abs.(coeffs2vals(tech, c)))
    return _chebtech_real_roots(c, scale)
end

function _chebtech_default_roots(tech, c::AbstractMatrix{Float64})
    size(c, 2) == 1 && return _chebtech_default_roots(tech, view(c, :, 1))
    r = [_chebtech_default_roots(tech, col) for col in eachcol(c)]
    return _chebtech_pad_roots(r, Float64)
end

# Persistent subdivision matrices (MATLAB `persistent TLeft TRight`).
const _ROOTS_TLEFT = Ref{Union{Nothing,Matrix{Float64}}}(nothing)
const _ROOTS_TRIGHT = Ref{Union{Nothing,Matrix{Float64}}}(nothing)
const _CHEBTECH_SUBDIVISION_LOCK = ReentrantLock()
const _ROOTS_SPLITPOINT = -0.004849834917525  # (an arbitrary number)

_chebptsAB(n, a, b) = (x = _chebtech_fit_nodes(ChebTech2, n, Float64); b .* (x .+ 1) ./ 2 .+ a .* (1 .- x) ./ 2)

function _roots_subdivisionMatrix(a, b)
    x = _chebptsAB(513, a, b)
    T = ones(513, 513)
    T[:, 2] = x
    for k in 3:513
        T[:, k] = 2 .* x .* T[:, k-1] .- T[:, k-2]
    end
    T = [T[513:-1:2, :]; T[1:512, :]]
    T = real.((_fftcols(T)::Matrix{ComplexF64}) ./ 512)
    T = triu([0.5 .* T[1:1, :]; T[2:512, :]; 0.5 .* T[513:513, :]])
    return T
end

function _chebtech_root_matrices()
    left, right = lock(_CHEBTECH_SUBDIVISION_LOCK) do
        return _ROOTS_TLEFT[], _ROOTS_TRIGHT[]
    end
    if left !== nothing && right !== nothing
        return left, right
    end

    # A cold subdivision FFT may wait for the planner. Release the cache
    # lock before building so a caller holding FFTW's lock can also enter.
    new_left = _roots_subdivisionMatrix(-1.0, _ROOTS_SPLITPOINT)
    new_right = _roots_subdivisionMatrix(_ROOTS_SPLITPOINT, 1.0)
    return lock(_CHEBTECH_SUBDIVISION_LOCK) do
        if _ROOTS_TLEFT[] === nothing || _ROOTS_TRIGHT[] === nothing
            _ROOTS_TLEFT[] = new_left
            _ROOTS_TRIGHT[] = new_right
        end
        return _ROOTS_TLEFT[]::Matrix{Float64}, _ROOTS_TRIGHT[]::Matrix{Float64}
    end
end

function _roots_main(c::AbstractVector, htol, options::_ChebtechRootOptions{All}) where {All}
    # Simplify the coefficients:
    tailMax = 5 * eps() * norm(c, 1)
    n = findlast(x -> abs(x) > tailMax, c)
    if n === nothing
        return options.zero_fun ? [0.0] : Float64[]
    elseif n == 1
        return c[1] == 0 && options.zero_fun ? [0.0] : Float64[]
    elseif n == 2
        r = -c[1] / c[2]
        if All
            return [r]
        elseif abs(imag(r)) > htol || abs(real(r)) > 1 + htol
            return Float64[]
        end
        return [clamp(real(r), -1, 1)]
    end

    # Truncate rather than alias before constructing the colleague matrix
    # or applying the subdivision transforms.
    truncated = view(c, 1:n)
    if !options.recurse || n <= 50
        r = _chebtech_root_colleague(truncated, options.qz)
        if !All
            return _chebtech_root_values(r, htol)
        elseif options.prune
            rho = mpower(sqrt(eps()), -1 / n)
            rho_roots = abs.(r .+ msqrt.(r .^ 2 .- 1))
            rho_roots[rho_roots .< 1] = 1 ./ rho_roots[rho_roots .< 1]
            return r[rho_roots .<= rho]
        end
        return r
    end

    splitPoint = _ROOTS_SPLITPOINT
    if n <= 513
        left, right = _chebtech_root_matrices()
        cLeft = view(left, 1:n, 1:n) * truncated
        cRight = view(right, 1:n, 1:n) * truncated
    else
        xLeft = _chebptsAB(n, -1.0, splitPoint)
        xRight = _chebptsAB(n, splitPoint, 1.0)
        x = [xLeft; xRight]
        v = n <= 4000 ? clenshaw(x, truncated) : vec(chebfun_ndct(x, truncated))
        cLeft = vals2coeffs(ChebTech2, view(v, 1:n))
        cRight = vals2coeffs(ChebTech2, view(v, (n+1):(2n)))
    end
    # Recurse on the subintervals and map roots back to [-1, 1]:
    rLeft = _roots_main(cLeft, 2 * htol, options)
    rRight = _roots_main(cRight, 2 * htol, options)
    return [(splitPoint - 1) / 2 .+ (splitPoint + 1) / 2 .* rLeft;
            (splitPoint + 1) / 2 .+ (1 - splitPoint) / 2 .* rRight]
end

function _chebtech_root_colleague(c::AbstractVector{T}, qz::Bool) where {T}
    m = length(c) - 1
    A = zeros(T, m, m)
    @inbounds for k in 1:m-1
        A[k, k+1] = A[k+1, k] = 0.5
    end
    A[m-1, m] = 1
    if qz
        # Generalized eigenvalue problem on the colleague pencil.
        cOld = c ./ norm(c, Inf)
        B = Matrix{T}(I, m, m)
        B[1, 1] = cOld[end]
        for k in 1:m
            A[k, 1] = -0.5 * cOld[m+1-k]
        end
        A[2, 1] += 0.5 * B[1, 1]
        return eigvals!(A, B; sortby=nothing)
    end
    @inbounds for k in 1:m
        A[k, 1] = -0.5 * c[m+1-k] / c[end]
    end
    A[2, 1] += 0.5
    return eigvals!(A; sortby=nothing)
end

function _chebtech_root_values(r, htol)
    out = Float64[]
    for z in r
        if abs(imag(z)) < htol && abs(real(z)) <= 1 + htol
            push!(out, clamp(real(z), -1, 1))
        end
    end
    return sort!(out)
end

# ------------------------------------------------------------ minandmax ------
"""
    vals, pos = minandmax(f::ChebTech)

Port of @chebtech/minandmax.m: global minimum (row 1) and maximum (row 2) of
each column of `f` and their locations (2 x m matrices).  For complex `f`
the extrema of `abs(f)` are returned.
"""
function minandmax(f::ChebTech)
    if !isreal(f)
        # Complex-valued case: work with the squared absolute value.
        realf = real(f)
        imagf = imag(f)
        h = times(realf, realf) + times(imagf, imagf)
        h = simplify(h)
        _, pos = minandmax(h)
        vals = feval(f, pos)
        vals = vals[:, 1:(size(pos, 2)+1):end]
        return vals, pos
    end
    # A raw empty coefficient matrix can still carry a component width.
    # Preserve the legacy errors from assigning an empty extremum or
    # indexing the empty result of mat2cell.
    if isempty(f) && size(f, 2) > 0
        if size(f, 2) == 1
            throw(MethodError(convert, (Float64, Float64[])))
        end
        throw(MethodError(getindex, (f, 1)))
    end
    return _chebtech_legacy_extrema(typeof(f), narrowreal(f.coeffs))
end

function _chebtech_legacy_extrema(tech, c::AbstractMatrix{Float64})
    n, m = size(c)
    vals = Matrix{Float64}(undef, 2, m)
    pos = similar(vals)
    m == 0 && return vals, pos
    dc = n <= 1 ? c : _computeDerCoeffs(c)
    xpts = _chebtech_fit_nodes(tech, n, Float64)
    for j in 1:m
        v, x = _chebtech_legacy_extrema_column(tech, view(c, :, j), view(dc, :, j), xpts)
        vals[1, j], vals[2, j] = v
        pos[1, j], pos[2, j] = x
    end
    return vals, pos
end

function _minandmaxColumn(f::ChebTech, fp::ChebTech, xpts)
    vals, pos = _chebtech_legacy_extrema_column(typeof(f), vec(f.coeffs), vec(fp.coeffs), xpts)
    return collect(vals), collect(pos)
end

function _chebtech_legacy_extrema_column(tech, c, dc, xpts)
    r = length(c) == 1 ? Float64[] : _chebtech_default_roots(tech, dc)
    return _chebtech_extrema_column(tech, c, r, xpts, true)
end

function _chebtech_extrema_column(tech, c, r, xpts, legacy)
    isempty(c) && throw(ArgumentError("extrema of an empty Chebyshev series"))
    length(c) == 1 && return (c[1], c[1]), (0.0, 0.0)
    candidates = [-1.0; r; 1.0]
    values = if legacy && length(c) > 4000 && length(candidates) > 4000
        vec(chebfun_ndct(candidates, _tomat(c)))
    else
        clenshaw(candidates, c)
    end
    lo, imin = mfindmin(values)
    hi, imax = mfindmax(values)
    xmin, xmax = candidates[imin], candidates[imax]

    # Check sample values in case roots missed a turning point. The MATLAB
    # legacy maximum check compares against a minimum and never changes hi.
    samples = coeffs2vals(tech, c)
    smin, ismin = mfindmin(samples)
    if smin < lo
        lo, xmin = smin, xpts[ismin]
    end
    if !legacy
        smax, ismax = mfindmax(samples)
        if smax > hi
            hi, xmax = smax, xpts[ismax]
        end
    end
    return (lo, hi), (xmin, xmax)
end

"""
    maximum(f::ChebTech)  -> 1 x m row of maxima (MATLAB `max(f)`)
    findmax(f::ChebTech)  -> (maxVal, maxPos) (MATLAB `[y, x] = max(f)`)

Port of @chebtech/max.m.
"""
Base.maximum(f::ChebTech) = minandmax(f)[1][2:2, :]
function Base.findmax(f::ChebTech)
    vals, pos = minandmax(f)
    return vals[2:2, :], pos[2:2, :]
end
"""
    minimum(f::ChebTech) / findmin(f::ChebTech)

Port of @chebtech/min.m (see `maximum`).
"""
Base.minimum(f::ChebTech) = minandmax(f)[1][1:1, :]
function Base.findmin(f::ChebTech)
    vals, pos = minandmax(f)
    return vals[1:1, :], pos[1:1, :]
end

# ------------------------------------------------------ boundary roots -------
"""
    g, rootsLeft, rootsRight = extractBoundaryRoots(f, numRoots=nothing)

Port of @chebtech/extractBoundaryRoots.m: divide out roots of `f` at the
endpoints, i.e. `f = (1+x)^rootsLeft (1-x)^rootsRight g`.  If `numRoots`
(2 x m: multiplicities at -1 and +1) is given, those are removed (if
present).
"""
function extractBoundaryRoots(f::ChebTech, numRoots = nothing)
    givenRoots = !(numRoots === nothing)
    m = size(f, 2)
    rootsLeft = zeros(1, m)
    rootsRight = zeros(1, m)
    if givenRoots
        numRoots = reshape(float.(collect(numRoots)), 2, :)
    end

    # Tolerance for a root (we will loosen this with each run of the loop):
    tol = 1e3 .* vscale(f) .* eps()
    endValues = abs.(feval_mat(f, [-1.0, 1.0]))

    # Get out of here quick if there are no roots to extract:
    if all(mminimum(endValues; dims = 1) .> tol)
        return f, rootsLeft, rootsRight
    end

    c = copy(f.coeffs)
    f = copy(f)
    while (!givenRoots && any(mminimum(endValues; dims = 1) .<= tol)) ||
          (givenRoots && any(numRoots .> 0))
        if !givenRoots
            if any(endValues[1, :] .<= vec(tol))
                sgn = 1.0
                ind = findall(endValues[1, :] .<= vec(tol))
                rootsLeft[ind] .+= 1
            else
                sgn = -1.0
                ind = findall(endValues[2, :] .<= vec(tol))
                rootsRight[ind] .+= 1
            end
        else
            if any(!iszero, numRoots[1, :])
                ind = vec(endValues[1:1, :] .<= tol)
                indNumRoots = numRoots[1, :] .> 0
                if mtrue(ind .== indNumRoots)
                    sgn = 1.0
                    numRoots[1, ind] .-= 1
                    rootsLeft = rootsLeft .+ 1
                else
                    numRoots[1, :] .= 0
                    continue
                end
            elseif any(!iszero, numRoots[2, :])
                ind = vec(endValues[2:2, :] .<= tol)
                indNumRoots = numRoots[2, :] .> 0
                if mtrue(ind .== indNumRoots)
                    sgn = -1.0
                    numRoots[2, ind] .-= 1
                    rootsRight = rootsRight .+ 1
                else
                    numRoots[2, :] .= 0
                    continue
                end
            end
        end

        # Construct the matrix for the recurrence:
        n = length(f)
        D = zeros(n - 1, n - 1)
        for i in 1:n-1
            D[i, i] = 0.5
            i + 1 <= n - 1 && (D[i, i+1] = sgn)
            i + 2 <= n - 1 && (D[i, i+2] = 0.5)
        end
        D[1, 1] = 1
        # Compute the new coefficients:
        c[1:end-1, ind] = sgn .* (UpperTriangular(D) \ c[2:end, ind])
        # Pad zero at the highest coefficients:
        c[end, ind] .= 0

        # Update the coefficients:
        f.coeffs = c
        c = copy(f.coeffs)
        # Update the endValues:
        endValues = abs.(feval_mat(f, [-1.0, 1.0]))
        # Loosen the tolerance for checking multiple roots:
        tol = 1e2 .* tol
    end
    # Simplify the result:
    f = simplify(f)
    return f, rootsLeft, rootsRight
end

"""
    out = isdecay(f::ChebTech)

Port of @chebtech/isdecay.m: 2 x m matrix whose entries are 1 where `f`
decays (to faster than linear order) at the left (row 1) / right (row 2)
endpoint.
"""
function isdecay(f::ChebTech)
    out = zeros(2, size(f, 2))
    tol = 1e2 * eps() .* vscale(f)
    if length(f) == 1
        c = narrowreal(f.coeffs)
        mask = vec((c .< tol) .| (c .== 0))
        if any(mask)
            out[:, mask] .= 1
        end
        return out
    end
    rootsLeft = zeros(2, size(f, 2))
    maskLeft = vec(abs.(get(f, :lval)) .< tol)
    if any(maskLeft)
        rootsLeft[1, maskLeft] .= 1
        g = extractBoundaryRoots(f, rootsLeft)[1]
        mask = vec(abs.(get(g, :lval)) .< 1e4 .* tol)
        if any(mask)
            out[1, mask] .= 1
        end
    end
    rootsRight = zeros(2, size(f, 2))
    maskRight = vec(abs.(get(f, :rval)) .< tol)
    if any(maskRight)
        rootsRight[2, maskRight] .= 1
        g = extractBoundaryRoots(f, rootsRight)[1]
        mask = vec(abs.(get(g, :rval)) .< 1e4 .* tol)
        if any(mask)
            out[2, mask] .= 1
        end
    end
    return out
end
