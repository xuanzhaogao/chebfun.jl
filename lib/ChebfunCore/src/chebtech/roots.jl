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
    if size(f.coeffs, 2) == 1
        return _roots_scalar(f, varargin...)
    end
    g = mat2cell(f)
    r = [_roots_scalar(g[j], varargin...) for j in 1:size(f.coeffs, 2)]
    mlr = maximum(length.(r))
    T = any(x -> eltype(x) <: Complex, r) ? ComplexF64 : Float64
    out = fill(T(NaN), mlr, length(r))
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

    # Get scaled coefficients for the recursive call:
    c = vec(f.coeffs ./ vscale(f))

    # Call the recursive rootsunit function:
    r = _roots_main(c, 100 * eps(), rootsPref)

    # Try to filter out spurious roots:
    if !_isemptyval(rootsPref.filter)
        r = msort(r)
        r = rootsPref.filter(r, f)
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

# Persistent subdivision matrices (MATLAB `persistent TLeft TRight`).
const _ROOTS_TLEFT = Ref{Union{Nothing,Matrix{Float64}}}(nothing)
const _ROOTS_TRIGHT = Ref{Union{Nothing,Matrix{Float64}}}(nothing)
const _ROOTS_SPLITPOINT = -0.004849834917525  # (an arbitrary number)

_chebptsAB(n, a, b) = (x = chebpts(ChebTech2, n); b .* (x .+ 1) ./ 2 .+ a .* (1 .- x) ./ 2)

function _roots_subdivisionMatrix(a, b)
    x = _chebptsAB(513, a, b)
    T = ones(513, 513)
    T[:, 2] = x
    for k in 3:513
        T[:, k] = 2 .* x .* T[:, k-1] .- T[:, k-2]
    end
    T = [T[513:-1:2, :]; T[1:512, :]]
    T = real.(_fftcols(T) ./ 512)
    T = triu([0.5 .* T[1:1, :]; T[2:512, :]; 0.5 .* T[513:513, :]])
    return T
end

function _roots_main(c::AbstractVector, htol, rootsPref)
    # Define these as persistent, need to compute only once.
    maxEigSize = 50
    splitPoint = _ROOTS_SPLITPOINT

    # Simplify the coefficients:
    tailMmax = 5 * eps() * norm(c, 1)
    # Find the final coefficient about tailMax:
    n = findlast(x -> abs(x) > tailMmax, c)
    # Should we truncate the coefficients?
    if n !== nothing && n > 1 && n < length(c)
        c = c[1:n]
    end

    zeroFun = mtrue(rootsPref.zeroFun)
    allr = mtrue(rootsPref.all)
    if n === nothing
        # Endpoint case (zero function):
        return zeroFun ? [0.0] : Float64[]
    elseif n == 1
        # Trivial case: constant function.
        return (c[1] == 0 && zeroFun) ? [0.0] : Float64[]
    elseif n == 2
        # Trivial case: linear function.
        r = -c[1] / c[2]
        if !allr
            if abs(imag(r)) > htol || real(r) < -(1 + htol) || real(r) > (1 + htol)
                return Float64[]
            else
                return [max(min(real(r), 1), -1)]
            end
        end
        return [r]
    elseif !mtrue(rootsPref.recurse) || n <= maxEigSize
        # Adjust the coefficients for the colleague matrix:
        cOld = collect(c)
        c = -0.5 .* c[1:end-1] ./ c[end]
        c[end-1] = c[end-1] + 0.5
        # Modified colleague matrix:
        oh = 0.5 .* ones(length(c) - 1)
        A = diagm(1 => oh, -1 => oh)
        A = Matrix{eltype(c)}(A)
        A[end-1, end] = 1
        A[:, 1] = flipud(c)
        if isfield(rootsPref, :qz) && mtrue(rootsPref.qz)
            # Compute roots by the generalized eigenvalue problem (QZ):
            cOld = cOld ./ norm(cOld, Inf)
            B = Matrix{eltype(cOld)}(I, size(A)...)
            B[1, 1] = cOld[end]
            cOld = -0.5 .* cOld[1:end-1]
            cOld[end-1] = cOld[end-1] + 0.5 * B[1, 1]
            A = Matrix{promote_type(eltype(A), eltype(cOld))}(A)
            A[:, 1] = flipud(cOld)
            r = eigvals(A, B; sortby = nothing)   # (LAPACK order, as MATLAB)
        else
            # Standard colleague matrix (QR algorithm):
            r = eigvals(A; sortby = nothing)   # (LAPACK order, as MATLAB)
        end
        # Clean the roots up a bit:
        if !allr
            # Remove dangling imaginary parts:
            mask = abs.(imag.(r)) .< htol
            r = real.(r[mask])
            # Keep roots inside [-1 1]:
            r = sort(r[abs.(r) .<= 1 + htol])
            # Correct roots over ends:
            if !isempty(r)
                r[1] = max(r[1], -1)
                r[end] = min(r[end], 1)
            end
        elseif mtrue(rootsPref.prune)
            rho = mpower(sqrt(eps()), -1 / n)
            rho_roots = abs.(r .+ msqrt.(r .^ 2 .- 1))
            rho_roots[rho_roots .< 1] = 1 ./ rho_roots[rho_roots .< 1]
            r = r[rho_roots .<= rho]
        end
        return r
    elseif n <= 513
        # If n <= 513 then we can compute the new coefficients with a
        # matrix-vector product.
        if _ROOTS_TLEFT[] === nothing
            _ROOTS_TLEFT[] = _roots_subdivisionMatrix(-1.0, splitPoint)
            _ROOTS_TRIGHT[] = _roots_subdivisionMatrix(splitPoint, 1.0)
        end
        TLeft = _ROOTS_TLEFT[]
        TRight = _ROOTS_TRIGHT[]
        # Compute the new coefficients:
        cLeft = TLeft[1:n, 1:n] * c
        cRight = TRight[1:n, 1:n] * c
        # Recurse:
        rLeft = _roots_main(cLeft, 2 * htol, rootsPref)
        rRight = _roots_main(cRight, 2 * htol, rootsPref)
        # Map roots back to [-1, 1]:
        return [(splitPoint - 1) / 2 .+ (splitPoint + 1) / 2 .* rLeft;
                (splitPoint + 1) / 2 .+ (1 - splitPoint) / 2 .* rRight]
    else
        # Otherwise, split using more traditional methods (i.e., Clenshaw):
        xLeft = _chebptsAB(n, -1.0, splitPoint)
        xRight = _chebptsAB(n, splitPoint, 1.0)
        if n <= 4000
            v = clenshaw([xLeft; xRight], c)
        else
            v = vec(chebfun_ndct([xLeft; xRight], c))
        end
        cLeft = vals2coeffs(ChebTech2, v[1:n])
        cRight = vals2coeffs(ChebTech2, v[n+1:end])
        # Recurse:
        rLeft = _roots_main(cLeft, 2 * htol, rootsPref)
        rRight = _roots_main(cRight, 2 * htol, rootsPref)
        # Map roots back to [-1, 1]:
        return [(splitPoint - 1) / 2 .+ (splitPoint + 1) / 2 .* rLeft;
                (splitPoint + 1) / 2 .+ (1 - splitPoint) / 2 .* rRight]
    end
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
    # Compute derivative:
    fp = diff(f)
    # Make the Chebyshev grid (used in minandmaxColumn).
    xpts = points(f)
    sizef2 = size(f, 2)
    if sizef2 == 1
        vals, pos = _minandmaxColumn(f, fp, xpts)
        return reshape(vals, 2, 1), reshape(pos, 2, 1)
    end
    pos = zeros(2, sizef2)
    vals = zeros(2, sizef2)
    g = mat2cell(f)
    gp = mat2cell(fp)
    for k in 1:sizef2
        vals[:, k], pos[:, k] = _minandmaxColumn(g[k], gp[k], xpts)
    end
    return vals, pos
end

function _minandmaxColumn(f::ChebTech, fp::ChebTech, xpts)
    pos = [0.0, 0.0]
    vals = [0.0, 0.0]
    if length(f) == 1
        vals = vec(feval_mat(f, pos))
        return vals, pos
    end
    # Compute turning points:
    r = roots(fp)
    r = [-1; r; 1]
    v = vec(feval_mat(f, r))
    # min
    vals[1], index = mfindmin(v)
    pos[1] = r[index]
    # Check values at Chebyshev points (in case roots missed something):
    values = vec(coeffs2vals(typeof(f), f.coeffs))
    vmin, vindex = mfindmin([vals[1]; values])
    if vmin < vals[1]
        vals[1] = vmin
        pos[1] = xpts[vindex-1]
    end
    # max
    vals[2], index = mfindmax(v)
    pos[2] = r[index]
    # (MATLAB uses min here, so this check never changes the result.)
    vmax, vindex = mfindmin([vals[2]; values])
    if vmax > vals[2]
        vals[2] = vmax
        pos[2] = xpts[vindex-1]
    end
    return vals, pos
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
        mask = vec((f.coeffs .< tol) .| (f.coeffs .== 0))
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
