# Port of @ballfun/ballfun.m and @ballfun/constructor.m (the BALLFUN
# constructor and its private helpers).

"""
    ballfun(F)                    F a function of (x, y, z) in Cartesian coordinates
    ballfun(F, "spherical")       F a function of (r, lambda, theta)
    ballfun(F)                    F an array of values
    ballfun(F, "coeffs")          F an array of Chebyshev-Fourier-Fourier coefficients
    ballfun(F, [m, n, p])         fixed discretization size
    ballfun(F, ..., "vectorize")
    ballfun()                     the empty BALLFUN

BALLFUN class for representing functions on the unit ball (port of the
MATLAB `ballfun` constructor).

Class for approximating functions defined on the unit ball.  The functions
should be smooth.  Ballfun objects can be constructed in a variety of ways:

 1. `ballfun(F)`, where F is a function in Cartesian coordinates (x,y,z),
    e.g., `(x,y,z) -> x*y*z + cos(x)`.
 2. `ballfun(F, "spherical")`, where F is a function in spherical
    coordinates (r,lambda,theta).  Here, r is the radial variable satisfying
    0 <= r <= 1, lambda is the azimuthal variable and satisfies
    -pi <= lambda <= pi and theta is the polar angle and satisfies
    0 <= theta < pi, e.g., `(r,lambda,theta) -> cos(r*cos(lambda)*sin(theta))`.
 3. `ballfun(F)`, where F = (f_ijk) is a tensor of numbers, used as function
    values at tensor of Chebyshev-Fourier-Fourier points in the intrinsic
    spherical coordinate system, i.e., [0,1]x[-pi,pi]x[0,pi].
 4. `ballfun(F, "coeffs")`, where F = (f_ijk) is a tensor of Chebyshev-
    Fourier-Fourier coefficients.
 5. `ballfun(F, [m,n,p])` returns a representation of F using a degree m
    Chebyshev approximation of F in the r (radial) direction, a degree n
    trigonometric approximation in the lambda (azimuthal) direction and a
    degree p trigonometric approximation in the theta (polar) direction.

A Julia function F is evaluated pointwise; a `VecOp` is called on whole
arrays of points (MATLAB's vectorized evaluation) unless "vectorize" is
given.

The BALLFUN software system is based on: N. Boulle, and A. Townsend,
Computing with functions on the ball, in preparation.

See also `chebfun2`, `chebfun3`, `diskfun`, `spherefun`, `ballfunv`.
"""
Base.@nospecializeinfer function ballfun(@nospecialize(args...))
    # Return an empty BALLFUN:
    if isempty(args) || _ballfun_isemptyop(args[1])
        return BallFun()
    end
    # Call the constructor, all the work is done here:
    return _ballfun_constructor(BallFun(), args[1], args[2:end]...)
end

BallFun(op::Union{Function,AbstractString}, args...) = ballfun(op, args...)

_ballfun_isemptyop(op) = op === nothing || (op isa AbstractArray && isempty(op)) ||
    (op isa AbstractString && isempty(op)) || (op isa BallFun && isempty(op))

# String comparisons of MATLAB option arguments.
_ballfun_streq(a, s) = (a isa AbstractString || a isa Symbol) && String(a) == s
_ballfun_streqi(a, s) = (a isa AbstractString || a isa Symbol) && lowercase(String(a)) == lowercase(s)

# ------------------------------------------------------------- constructor ---
Base.@nospecializeinfer function _ballfun_constructor(f::BallFun, @nospecialize(op), @nospecialize(varargin...))
    op, pref, isVectorized, fixedSize = _ballfun_parseInputs(op, varargin...)

    # Set preferences:
    tech = pref.tech
    tpref = techPref(tech)
    grid1 = Int(tpref.minSamples)
    grid2 = Int(tpref.minSamples)
    grid3 = Int(tpref.minSamples)
    # Ensure m is odd, n is even, p is even greater than 4
    grid1 = grid1 + 1 - mod(grid1, 2)
    grid2 = grid2 + mod(grid2, 2)
    grid3 = max(4, grid3 + mod(grid3, 2))

    maxSample = tpref.maxLength # maxSample = max grid dimensions.

    if op isa BallFun                           # BALLFUN( BALLFUN )
        f = simplify(op)
        f = _ballfun_fixTheSize(f, fixedSize)
        return f
    elseif op isa Number || op isa AbstractArray{<:Number}   # BALLFUN( DOUBLE )
        f = _ballfun_constructFromDouble(f, op)
        f = _ballfun_fixTheSize(f, fixedSize)
        return f
    end

    isHappy = false     # We are currently unresolved.
    failure = false     # Reached max discretization size without being happy.
    cutoffs = (0, 0, 0)
    resolved = (false, false, false)

    while !isHappy && !failure
        # Main loop of the constructor
        vals, _ = _ballfun_evaluate(op, (grid1, grid2, grid3), isVectorized)

        # Does the function blow up or evaluate to NaN?:
        vscale = maximum(abs, vals)
        if isinf(vscale)
            cheb_error("CHEBFUN:BALLFUN:constructor:inf",
                       "Function returned INF when evaluated")
        elseif any(isnan, vals)
            cheb_error("CHEBFUN:BALLFUN:constructor:nan",
                       "Function returned NaN when evaluated")
        end

        # If the size of the function is above maxSample then stop.
        if max(grid1 * grid2, grid2 * grid3, grid1 * grid3) > maxSample
            cheb_warn("CHEBFUN:BALLFUN:constructor:dimensions",
                      "Not well-approximated by a Chebyshev-Fourier-Fourier expansion.")
            failure = true
        end

        grid1, grid2, grid3, cutoffs, resolved = _ballfun_ballfunHappiness(vals)
        isHappy = all(resolved)
    end

    # Evaluate at correct points for the BMC
    # Ensure m is odd, n is even, p is even greater than 4
    grid1 = cutoffs[1] + 1 - mod(cutoffs[1], 2)
    grid2 = cutoffs[2] + mod(cutoffs[2], 2)
    grid3 = max(4, cutoffs[3] + mod(cutoffs[3], 2))
    vals, isReal = _ballfun_evaluate(op, (grid1, grid2, grid3), isVectorized)

    # We are now happy so make a BALLFUN from its values:
    cfs = vals2coeffs(BallFun, vals)

    # Simplify:
    cfs = _ballfun_chop(cfs, resolved, cutoffs)

    f = copy(f)
    f.coeffs = cfs
    f.isReal = isReal
    f.domain = [0, 1, -pi, pi, 0, pi]
    f = _ballfun_fixTheSize(f, fixedSize)
    return f
end

# ------------------------------------------------------ constructFromDouble ---
# Construct BALLFUN from matrix of values F = (f_ijk), the numbers fijk are
# used as function values at tensor equally-spaced points in the intrinsic
# spherical coordinate system, i.e., [0,1]x[-pi,pi]x[0,pi].
function _ballfun_constructFromDouble(f::BallFun, op)
    if length(op) == 1
        c = op isa AbstractArray ? first(op) : op
        return ballfun((x, y, z) -> c + 0 * x)
    end

    # Double and impose BMC structure
    vals, isReal = _ballfun_ImposeBMC(_ballfun_arr3(op))

    # Transform to coefficients
    f = copy(f)
    f.coeffs = vals2coeffs(BallFun, vals)
    f.isReal = isReal
    f.domain = [0, 1, -pi, pi, 0, pi]
    return simplify(f)
end

# ---------------------------------------------------------------- evaluate ---
# Evaluate at a Cheb-Fourier-Fourier grid of size S: returns the
# S(1)xS(2)xS(3) values of g at a Chebyshev-Fourier-Fourier grid for the
# function g(r, lambda, theta) (doubled up, with the BMC-III structure).
Base.@nospecializeinfer function _ballfun_evaluate(@nospecialize(op), S, isVectorized::Bool)
    m, n, p = S

    # Evaluation points (assuming m odd, n even and p even > 4)
    r = chebpts(m)
    lam = [pi .* trigpts(n); pi]
    th = [pi .* trigpts(p); pi]

    # Build the grid of evaluation points
    rg = r[m÷2+1:m]
    # g : evaluation at [0,1] x [-pi,0] x [0,pi]
    g = _ballfun_evalgrid(op, rg, lam[1:n÷2+1], th[p÷2+1:p+1], isVectorized)
    # h : evaluation at [0,1] x [0,pi] x [0,pi]
    h = _ballfun_evalgrid(op, rg, lam[n÷2+1:end], th[p÷2+1:p+1], isVectorized)

    # Double the function in r and theta
    return _ballfun_ImposeBMC(g, h)
end

# Evaluate f1(r,lam,th) = op(r,lam,th) + 0*r + 0*lam + 0*th on the ndgrid of
# the vectors r, l, t.
Base.@nospecializeinfer function _ballfun_evalgrid(@nospecialize(op), r::AbstractVector,
                                                   l::AbstractVector, t::AbstractVector, isVectorized::Bool)
    if op isa VecOp && !isVectorized
        rr = [r[i] for i in eachindex(r), j in eachindex(l), k in eachindex(t)]
        ll = [l[j] for i in eachindex(r), j in eachindex(l), k in eachindex(t)]
        tt = [t[k] for i in eachindex(r), j in eachindex(l), k in eachindex(t)]
        v = op.f(rr, ll, tt)
        if v isa Number
            v = fill(v, size(rr))
        end
        v = reshape(v, size(rr))
        return _ballfun_arr3(v .+ 0 .* rr .+ 0 .* ll .+ 0 .* tt)
    end
    return _ballfun_arr3(_ballfun_samplegrid(op, r, l, t))
end

@noinline function _ballfun_samplegrid(op::F, r, l, t) where {F}
    return [_ballfun_f1(op, r[i], l[j], t[k])
            for i in eachindex(r), j in eachindex(l), k in eachindex(t)]
end

# Pointwise evaluation of op (with the dependence on r, lambda and theta).
function _ballfun_f1(op, r, l, t)
    v = _ballfun_evalscalar(op, r, l, t)
    return v + 0 * r + 0 * l + 0 * t
end
_ballfun_evalscalar(op, r, l, t) = (v = op(r, l, t); v isa AbstractArray ? first(v) : v)
_ballfun_evalscalar(op::VecOp, r, l, t) = (v = op.f(r, l, t); v isa AbstractArray ? first(v) : v)
_ballfun_evalscalar(op::Number, r, l, t) = op

# ---------------------------------------------------------------- ImposeBMC --
# Take a tensor of values on [0,1]x[-pi,pi[,[0,pi] and double it in the
# direction r and theta, then impose the BMCIII structure.
function _ballfun_ImposeBMC(f::AbstractArray, h = nothing)
    if h === nothing
        # Get the size
        m, n, p = size(f)

        if mod(n, 2) != 0
            cheb_error("CHEBFUN:BALLFUN:constructor:sizevalues",
                       "When constructing from values the number of columns must be even.")
        end

        if p < 2
            cheb_error("CHEBFUN:BALLFUN:constructor:sizevalues",
                       "When constructing from values the number of tubes must be greater than 2.")
        end

        # Define the functions g on [0,1]x[-pi,0]x[0,pi] and h on [0,1]x[0,pi]x[0,pi]
        g = f[:, 1:n÷2+1, :]
        h = f[:, [collect(n÷2+1:n); 1], :]
    else
        # Get the size
        m, n, p = size(f)

        g = copy(f)
        h = copy(h)
        # Doubled size in theta
        n = 2 * n - 2
    end
    T = (eltype(g) <: Complex || eltype(h) <: Complex) ? ComplexF64 : Float64
    g = Array{T,3}(g)
    h = Array{T,3}(h)

    # Doubled size in r
    m = 2 * m - 1

    # Doubled size in theta
    p = 2 * p - 2

    vals = zeros(T, m, n, p)

    ## Impose BMC-III Structure
    # f(0,:,:) = constant
    # Count lambda = pi only once
    # Compute the mean of f evaluated at r = 0
    g0 = g[1, :, :]
    h0 = h[1, 2:end, :]
    m_zeroR = mmean([mmean(vec(g0)), mmean(vec(h0))])
    g[1, :, :] .= m_zeroR
    h[1, :, :] .= m_zeroR

    # f(r,:,0) = constant
    m_zeroT = _ballfun_rowmean([_ballfun_rowmean(g[:, :, 1]) _ballfun_rowmean(h[:, 2:end, 1])])
    g[:, :, 1] = repeat(m_zeroT, 1, size(g, 2))
    h[:, :, 1] = repeat(m_zeroT, 1, size(g, 2))

    # f(r,:,pi) = constant
    m_piT = _ballfun_rowmean([_ballfun_rowmean(g[:, :, end]) _ballfun_rowmean(h[:, 2:end, end])])
    g[:, :, end] = repeat(m_piT, 1, size(g, 2))
    h[:, :, end] = repeat(m_piT, 1, size(g, 2))

    ## Flip g and h on the radial direction
    flip1g = reverse(g[1+mod(m, 2):end, :, :]; dims = 1)
    flip1h = reverse(h[1+mod(m, 2):end, :, :]; dims = 1)

    ## Fill in vals
    m2 = m ÷ 2
    p2 = (p + 1) ÷ 2
    n2 = n ÷ 2
    # [0,1] x [-pi,0] x [0,pi[
    vals[m2+1:m, 1:n2+1, p2+1:p] = g[:, :, 1:end-1]
    # [0,1] x [0,pi[ x [0,pi[
    vals[m2+1:m, n2+1:n, p2+1:p] = h[:, 1:end-1, 1:end-1]
    # [-1,0[ x [-pi,0] x [0,pi[
    vals[1:m2, 1:n2+1, p2+1:p] = reverse(flip1h[:, :, 2:end]; dims = 3)
    # [-1,0[ x [0,pi[ x [0,pi[
    vals[1:m2, n2+1:n, p2+1:p] = reverse(flip1g[:, 1:end-1, 2:end]; dims = 3)
    # [0,1] x [-pi,0] x [-pi,0]
    vals[m2+1:m, 1:n2+1, 1:p2] = reverse(h[:, :, 2:end]; dims = 3)
    # [0,1] x [0,pi[ x [-pi,0]
    vals[m2+1:m, n2+1:n, 1:p2] = reverse(g[:, 1:end-1, 2:end]; dims = 3)
    # [-1,0[ x [0,pi[ x [-pi,0]
    vals[1:m2, n2+1:n, 1:p2] = flip1h[:, 1:end-1, 1:end-1]
    # [-1,0[ x [-pi,0] x [-pi,0]
    vals[1:m2, 1:n2+1, 1:p2] = flip1g[:, :, 1:end-1]

    # Check if the function is real
    if norm(vec(imag.(vals))) < 1e5 * eps()
        isReal = true
        vals = real.(vals)
    else
        isReal = false
    end
    return narrowreal(vals), isReal
end

# MATLAB mean(A, 2) of a matrix (row means), as a column vector.
_ballfun_rowmean(A::AbstractMatrix) = vec(msum(A, 2)) ./ size(A, 2)

# -------------------------------------------------------------- fixTheSize ---
# Fix the size of f to the one provided by fixedSize
function _ballfun_fixTheSize(f::BallFun, fixedSize)
    if fixedSize !== nothing && !isempty(fixedSize)
        f = copy(f)
        f.coeffs = coeffs3(f, fixedSize[1], fixedSize[2], fixedSize[3])
    end
    return f
end

# -------------------------------------------------------------- parseInputs ---
# Parse user inputs to BALLFUN.
Base.@nospecializeinfer function _ballfun_parseInputs(@nospecialize(op), @nospecialize(varargin...))
    isVectorized = false
    isCoeffs = false
    fixedSize = nothing
    pref = chebfunpref()
    varargin = collect(Any, varargin)

    # Preferences structure given?
    isPref = findall(p -> p isa ChebfunPref, varargin)
    if !isempty(isPref)
        pref = varargin[isPref[1]]
        deleteat!(varargin, isPref)
    end

    if op isa AbstractString     # BALLFUN( CHAR )
        op = _ballfun_str2op(op)
    end

    if op isa Function
        # Check for polar coords
        ispolar = any(a -> _ballfun_streq(a, "polar"), varargin) ||
                  any(a -> _ballfun_streq(a, "spherical"), varargin)
        if !ispolar
            op = _ballfun_cart2sphop(op)
        end
    end

    for k in eachindex(varargin)
        a = varargin[k]
        if _ballfun_streqi(a, "eps")
            pref = copy(pref)
            pref.cheb3Prefs.chebfun3eps = varargin[k+1]
        elseif _ballfun_streqi(a, "vectorize") || _ballfun_streqi(a, "vectorise")
            isVectorized = true
        elseif _ballfun_streqi(a, "coeffs")
            isCoeffs = true
        elseif (a isa AbstractArray{<:Real} || a isa Tuple) && length(a) == 3
            fixedSize = [Int(v) for v in a]
        end
    end

    if isCoeffs
        # We have all we need:
        cfs = op
        # Test if the matrix is sparse (handled by the coefficient normalisation)
        op = BallFun()
        op.coeffs = cfs
        cfs = op.coeffs

        # Check if the function is real
        _, n, p = size(cfs)
        # Check if f = conj(f) on the coeffs
        CheckReal = cfs[:, 2-mod(n, 2):n÷2+1, 2-mod(p, 2):p÷2+1] .-
                    conj.(cfs[:, end:-1:n÷2+1, end:-1:p÷2+1])
        bReal = _ballfun_infnorm(CheckReal) < 1e7 * eps()
        # Additional check if n or p is even
        if mod(n, 2) == 0
            CheckReal = cfs[:, 1, :]
            bReal = bReal && (_ballfun_infnorm(CheckReal) < 1e7 * eps())
        end
        if mod(p, 2) == 0
            CheckReal = cfs[:, :, 1]
            bReal = bReal && (_ballfun_infnorm(CheckReal) < 1e7 * eps())
        end
        op.isReal = bReal
    end

    # If the vectorize flag is off, do we need to give user a warning?
    if !isVectorized && !(op isa Number || op isa AbstractArray{<:Number}) && !isCoeffs # another check
        isVectorized, op = _ballfun_vectorCheck(op)
    end
    return op, pref, isVectorized, fixedSize
end

# MATLAB norm(X(:), inf).
_ballfun_infnorm(X::AbstractArray) = isempty(X) ? 0.0 : maximum(abs, X)

# Compose a Cartesian op with x = r*sin(th)*cos(lam), y = r*sin(th)*sin(lam),
# z = r*cos(th).
function _ballfun_cart2sphop(op::F) where {F}
    if op isa VecOp
        f = op.f
        return VecOp((r, lam, th) -> f(r .* sin.(th) .* cos.(lam), r .* sin.(th) .* sin.(lam),
                                       r .* cos.(th)))
    end
    return (r, lam, th) -> op(r * sin(th) * cos(lam), r * sin(th) * sin(lam), r * cos(th))
end

# --------------------------------------------------------------- vectorCheck ---
# Check for cases like op = @(x,y,z) x*y^2*z.  (Julia functions are evaluated
# pointwise; a VECOP is called on the 2x2x2 grid as in MATLAB.)
function _ballfun_vectorCheck(@nospecialize(op))
    isVectorized = false
    xv = [-1.0, 1.0]
    yv = [-pi, pi] .* 1.0
    zv = [-pi, pi] .* 1.0
    xx = [xv[i] for i in 1:2, j in 1:2, k in 1:2]
    yy = [yv[j] for i in 1:2, j in 1:2, k in 1:2]
    zz = [zv[k] for i in 1:2, j in 1:2, k in 1:2]
    A = try
        _ballfun_vectorCheck_eval(op, xx, yy, zz)
    catch err
        err isa InterruptException && rethrow()
        _ballfun_throwVectorWarning()
        isVectorized = true
        return isVectorized, op
    end

    if any(isinf, A)
        cheb_error("CHEBFUN:BALLFUN:constructor:inf",
                   "Function returned INF when evaluated")
    elseif any(isnan, A)
        cheb_error("CHEBFUN:BALLFUN:constructor:nan",
                   "Function returned NaN when evaluated")
    end
    if op isa VecOp && length(A) == 1
        op0 = op.f
        op = VecOp((x, y, z) -> op0(x, y, z) .+ 0 .* x .+ 0 .* y .+ 0 .* z)
    end
    return isVectorized, op
end

function _ballfun_vectorCheck_eval(@nospecialize(op), xx, yy, zz)
    if op isa VecOp
        v = op.f(xx, yy, zz)
        return v isa Number ? [v] : v
    elseif op isa BallFun
        return feval(op, xx, yy, zz)
    end
    return [_ballfun_evalscalar(op, xx[i], yy[i], zz[i]) for i in eachindex(xx)]
end

function _ballfun_throwVectorWarning()
    cheb_warn("CHEBFUN:BALLFUN:constructor:vectorize",
              "Function did not correctly evaluate on an array.\n" *
              "Turning on the 'vectorize' flag. Did you intend this?\n" *
              "Use the 'vectorize' flag in the BALLFUN constructor\n" *
              "call to avoid this warning message.")
end

# ------------------------------------------------------------------ str2op ---
# OP = STR2OP(OP), finds independent variables in a string and returns an op
# handle than can be evaluated (pointwise; simple MATLAB expressions only).
function _ballfun_str2op(op::AbstractString)
    expr = _str2op_parse(op)
    vars = String[]
    _str2op_symvar!(vars, expr, false)
    vars = sort(unique(vars))       # Independent variables
    numVars = length(vars)
    if numVars == 0
        fn = Core.eval(_ChebfunStrOps, :((x, y, z) -> $expr))
    elseif numVars == 1
        v = Symbol(vars[1])
        fn = Core.eval(_ChebfunStrOps, :(($v, myVarBeta, myVarGamma) -> $expr))
    elseif numVars == 2
        v1 = Symbol(vars[1]); v2 = Symbol(vars[2])
        fn = Core.eval(_ChebfunStrOps, :(($v1, $v2, myVarGamma) -> $expr))
    elseif numVars == 3
        v1 = Symbol(vars[1]); v2 = Symbol(vars[2]); v3 = Symbol(vars[3])
        fn = Core.eval(_ChebfunStrOps, :(($v1, $v2, $v3) -> $expr))
    else
        cheb_error("CHEBFUN:BALLFUN:constructor:str2op:depvars",
                   "Too many independent variables in string input.")
    end
    return (a, b, c) -> Base.invokelatest(fn, a, b, c)
end

# ------------------------------------------------------- ballfunHappiness ---
# Check if the function has been resolved.
function _ballfun_ballfunHappiness(vals::AbstractArray)
    vscl = max(1, maximum(abs, vals))
    cfs = vals2coeffs(BallFun, vals)

    resolved, cutoffs = _ballfun_happiness(cfs, vscl)
    resolved_r, resolved_l, resolved_t = resolved

    grid1, grid2, grid3 = size(vals)
    if !resolved_r
        grid1 = mround(Int, 1.5 * size(vals, 1))
        grid1 = grid1 + 1 - mod(grid1, 2)
    end
    if !resolved_l
        grid2 = mround(Int, 1.5 * size(vals, 2))
        grid2 = grid2 + mod(grid2, 2)
    end
    if !resolved_t
        grid3 = mround(Int, 1.5 * size(vals, 3))
        grid3 = max(4, grid3 + mod(grid3, 2))
    end
    return grid1, grid2, grid3, cutoffs, resolved
end
