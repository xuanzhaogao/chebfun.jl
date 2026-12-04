# Ports of the @chebfun2 methods that are not @separableApprox wrappers:
# chebpts2, coeffs2, chebcoeffs2, chebpolyval2, coeffs2vals, vals2coeffs,
# sample, isPeriodicTech, diffx, diffy, discriminant, eig, fred, volt,
# jacobian, outerProduct, paduaVals2coeffs, pol2cart, sph2cart, poldec,
# potential, sphere, ellipsoid, sumdisk, disp/display, and the top-level
# chebpts2 and chebfun2eps.

"""
    xx, yy = chebpts2(nx)
    xx, yy = chebpts2(nx, ny)
    xx, yy = chebpts2(nx, ny, [a, b, c, d])
    xx, yy = chebpts2(nx, ny, [a, b, c, d], kind)

Chebyshev tensor product grid (port of chebpts2.m / @chebfun2/chebpts2.m):
an `ny x nx` meshgrid of Chebyshev points of the 2nd (default) or 1st kind
on [a, b] x [c, d] (default [-1, 1]^2).
"""
function chebpts2(nx::Integer, ny::Integer = nx, D = nothing, kind = 2)
    if D !== nothing
        # Third argument should be a domain.
        D = Float64.(vec(collect(D)))   # make a row vector.
        if length(D) != 4
            cheb_error("CHEBFUN:CHEBFUN2:chebpts2:domain", "Unrecognised domain.")
        end
    else  # Default to the canonical domain.
        D = [-1.0, 1.0, -1.0, 1.0]
    end
    # Get points:
    x = chebpts(nx, D[1:2], kind)
    y = chebpts(ny, D[3:4], kind)
    # Tensor product.
    return _sa_meshgrid(x, y)
end
chebfun2_chebpts2(args...) = chebpts2(args...)

"""
    chebfun2eps()            # current default chebfun2eps
    chebfun2eps(val)         # set the default
    chebfun2eps("factory")   # reset to the factory value

Port of chebfun2eps.m: get or set the default value of the chebfun2eps
preference (`chebfunpref_setDefaults([:cheb2Prefs, :chebfun2eps], val)`).
"""
function chebfun2eps(val = nothing)
    if val === nothing
        # Return current chebfun2eps:
        return chebfunpref().cheb2Prefs.chebfun2eps
    end
    if _sa_streq(val, "factory")
        chebfunpref_setDefaults([:cheb2Prefs, :chebfun2eps], "factory")
    else
        v = val isa AbstractString ? Core.eval(_ChebfunStrOps, Meta.parse(val)) : val
        if v isa Number
            chebfunpref_setDefaults([:cheb2Prefs, :chebfun2eps], v)
        else
            cheb_error("CHEBFUN:chebfun2eps:unknownOption", "Unknown CHEBFUN2EPS option.")
        end
    end
    return nothing
end

# --------------------------------------------------------- coefficients ------
"""
    X = chebcoeffs2(f)
    A, D, B = chebcoeffs2(f; nargout = 3)

Bivariate expansion coefficients (port of @separableApprox/chebcoeffs2.m):
`f = sum_{i,j} X(i+1,j+1) T_i(y) T_j(x)`; with three outputs the low rank
form `X = A * D * B.'`.
"""
function chebcoeffs2(f::SeparableApprox; nargout::Int = 1)
    if isempty(f)
        return Float64[]
    end
    if iszero(f)
        return 0.0
    end
    # Get the low rank representation for f:
    cols, d, rows = cdr(f; nargout = 3)
    # Get the coeffs of the rows and the columns:
    cols_coeffs = _sa_chebcoeffs(cols)
    rows_coeffs = _sa_chebcoeffs(rows)
    if nargout <= 1
        # Return the matrix of coefficients
        return cols_coeffs * d * transpose(rows_coeffs)
    elseif nargout <= 3
        return cols_coeffs, d, rows_coeffs
    else
        # Two output variables are not allowed.
        cheb_error("CHEBFUN:SEPARABLEAPPROX:chebcoeffs2:outputs", "Incorrect number of outputs.")
    end
end

# MATLAB chebcoeffs(f[, n]) of an array-valued CHEBFUN as an n x k Matrix.
function _sa_chebcoeffs(c::ChebFun, args...)
    C = chebcoeffs(c, args...)
    return C isa AbstractVector ? reshape(C, :, 1) : (C isa Number ? fill(C, 1, 1) : C)
end

"""
    X = coeffs2(f)
    C, D, R = coeffs2(f; nargout = 3)
    X = coeffs2(f, m, n)

Bivariate Chebyshev expansion coefficients of f (port of
@chebfun2/coeffs2.m); with M, N the coefficients are returned as an M x N
matrix (padded or truncated).
"""
function coeffs2(f::ChebFun2, m = nothing, n = nothing; nargout::Int = 1)
    if isempty(f)
        if nargout <= 1
            return Float64[]
        elseif nargout == 3
            return Float64[], Float64[], Float64[]
        else
            # Two or four+ output variables are not allowed.
            cheb_error("CHEBFUN:CHEBFUN2:coeffs2:outputs", "Incorrect number of outputs.")
        end
    end
    nargin = 1 + (m !== nothing) + (n !== nothing)

    # If f is the zero function:
    if iszero(f)
        if nargin == 2
            n = m
        elseif nargin == 1
            # Fix convention between degrees begin [degX, degY] = length(f) and
            # the coefficient matrix being returned in meshgrid form.
            n, m = length(f; nargout = 2)   # This line should not be [m,n]=length(f)!
        end
        if nargout <= 1
            return zeros(m, n)
        elseif nargout == 3
            return zeros(m, 1), fill(1.0, 1, 1), zeros(n, 1)
        else
            # Two or four+ output variables are not allowed.
            cheb_error("CHEBFUN:CHEBFUN2:coeffs2:outputs", "Incorrect number of outputs.")
        end
    end

    cols_coeffs, d, rows_coeffs = chebcoeffs2(f; nargout = 3)

    if nargin == 2
        n = m
    end
    if nargin > 1
        mf = size(cols_coeffs, 1)
        nf, rf = size(rows_coeffs)
        if mf <= m
            cols_coeffs = [cols_coeffs; zeros(m - mf, rf)]
        else
            cols_coeffs = cols_coeffs[1:m, :]
        end
        if nf <= n
            rows_coeffs = [rows_coeffs; zeros(n - nf, rf)]
        else
            rows_coeffs = rows_coeffs[1:n, :]
        end
    end

    if nargout <= 1
        # Return the matrix of coefficients
        return cols_coeffs * d * transpose(rows_coeffs)
    elseif nargout == 3
        return cols_coeffs, d, rows_coeffs
    else
        # Two or four+ output variables are not allowed.
        cheb_error("CHEBFUN:CHEBFUN2:coeffs2:outputs", "Incorrect number of outputs.")
    end
end

"""
    X = chebpolyval2(f)
    U, D, V = chebpolyval2(f; nargout = 3)
    X = chebpolyval2(f, m, n)

Values on a tensor product grid (port of @chebfun2/chebpolyval2.m):
`X = U * D * V.'`.
"""
function chebpolyval2(f::ChebFun2, args...; nargout::Int = 1)
    # Empty check.
    isempty(f) && return Float64[]
    if length(args) == 0
        # Get degrees:
        m, n = length(f; nargout = 2)
    elseif length(args) == 1
        cheb_error("CHEBFUN:CHEBFUN2:chebpolyval2:inputs", "Dimension not specified.")
    else
        m = args[1]
        n = args[2]
    end
    # Get the low rank representation for f.
    cols, d, rows = cdr(f; nargout = 3)
    tech = chebfunpref().tech
    C = coeffs2vals(tech, _sa_chebcoeffs(cols, n))
    R = coeffs2vals(tech, _sa_chebcoeffs(rows, m))
    # Evaluate:
    if nargout <= 1
        return C * d * transpose(R)
    else
        return C, d, R
    end
end

"""
    V = chebfun2_coeffs2vals(C)
    U, S, V = chebfun2_coeffs2vals(C, D, R)

Convert a matrix of bivariate Chebyshev coefficients to values on a tensor
Chebyshev grid (port of the static method chebfun2.coeffs2vals); with three
inputs the low rank form is kept.
"""
function chebfun2_coeffs2vals(U, varargin...)
    if length(varargin) == 0
        U = _sa_coeffs2vals(ChebTech2, U)
        U = permutedims(_sa_coeffs2vals(ChebTech2, permutedims(_sa_asmat(U))))
        return U
    elseif length(varargin) == 2
        S = varargin[1]
        V = varargin[2]
        U = _sa_coeffs2vals(ChebTech2, U)
        V = _sa_coeffs2vals(ChebTech2, V)
        return U, S, V
    else
        cheb_error("CHEBFUN:CHEBFUN2:coeffs2vals:inputs",
                   "The number of input arguments should be one or two.")
    end
end

"""
    C = chebfun2_vals2coeffs(V)
    U, S, V = chebfun2_vals2coeffs(U, S, V)

Convert a matrix of values on a tensor Chebyshev grid to bivariate Chebyshev
coefficients (port of the static method chebfun2.vals2coeffs).
"""
function chebfun2_vals2coeffs(U, varargin...)
    tech = chebfunpref().tech
    if length(varargin) == 0
        U = _sa_vals2coeffs(tech, U)
        U = permutedims(_sa_vals2coeffs(tech, permutedims(_sa_asmat(U))))
        return U
    elseif length(varargin) == 2
        S = varargin[1]
        V = varargin[2]
        U = _sa_vals2coeffs(tech, U)
        V = _sa_vals2coeffs(tech, V)
        return U, S, V
    else
        cheb_error("CHEBFUN:CHEBFUN2:vals2coeffs:inputs",
                   "The number of input arguments should be one or two.")
    end
end
_sa_asmat(x::Number) = fill(x, 1, 1)
_sa_asmat(x::AbstractVector) = reshape(x, :, 1)
_sa_asmat(x::AbstractMatrix) = x
_sa_vals2coeffs(T, c::Number) = vals2coeffs(T, c)
_sa_vals2coeffs(T, c::AbstractVector) = vals2coeffs(T, reshape(collect(c), :, 1))
_sa_vals2coeffs(T, c::AbstractMatrix) = vals2coeffs(T, Matrix(c))

"""
    X = sample(f::ChebFun2)
    X = sample(f, m)
    X = sample(f, m, n)
    U, D, V = sample(f, ...; nargout = 3)

Values of f on a tensor product grid (port of @chebfun2/sample.m), of size
n x m (default the lengths of the slices); with three outputs the low rank
representation `X = U * D * V.'`.
"""
function sample(f::ChebFun2, varargin...; nargout::Int = 1)
    # Empty check.
    isempty(f) && return Float64[]
    # Get grid size to evaluate on:
    m, n = length(f; nargout = 2)
    if length(varargin) > 0
        m = varargin[1]
        n = m
    end
    if length(varargin) > 1
        n = varargin[2]
    end
    # Use CDR decomposition so we can keep it in low rank form:
    C, D, R = cdr(f; nargout = 3)
    Cvals = _sa_asmat(sample(C, n))
    Rvals = _sa_asmat(sample(R, m))
    # Evaluate:
    if nargout <= 1
        return Cvals * D * transpose(Rvals)
    else
        return Cvals, D, Rvals
    end
end

"""
    isPeriodicTech(f::ChebFun2)

True if the columns and rows of f are made of a TECH of periodic functions
(port of @chebfun2/isPeriodicTech.m).
"""
isPeriodicTech(f::ChebFun2) = isPeriodicTech(f.cols) & isPeriodicTech(f.rows)

# ----------------------------------------------------------- derivatives -----
"""
    diffx(f, n = 1)

Differentiate a CHEBFUN2 with respect to its first argument; `diff(f, n, 2)`
(port of @chebfun2/diffx.m).
"""
diffx(f::ChebFun2, n = 1) = diff(f, n, 2)

"""
    diffy(f, n = 1)

Differentiate a CHEBFUN2 with respect to its second argument; `diff(f, n, 1)`
(port of @chebfun2/diffy.m).
"""
diffy(f::ChebFun2, n = 1) = diff(f, n, 1)

"""
    H = discriminant(f, x, y)
    H = discriminant(f, g, x, y)

Determinant of the Hessian of a CHEBFUN2 at (x,y), or of the bordered
Hessian of f with g (port of @chebfun2/discriminant.m).
"""
function discriminant(f::ChebFun2, x, y, varargin...)
    # Empty check:
    isempty(f) && return Float64[]
    # Mixed second partial derivatives:
    fxx = diff(f, 2, 2)
    fyy = diff(f, 2, 1)
    fxy = diff(f, [1, 1])
    if length(varargin) == 0      # Standard Hessian
        # Evaluate at (x,y):
        fxx = feval(fxx, x, y)
        fxy = feval(fxy, x, y)
        fyy = feval(fyy, x, y)
        return fxx .* fyy .- fxy .^ 2
    elseif length(varargin) == 1  # Bordered Hessian
        # Parse user inputs:
        g = x
        x = y
        y = varargin[1]
        # Evaluate at (x,y):
        fxx = feval(fxx, x, y)
        fyy = feval(fxy, x, y)
        fxy = feval(fyy, x, y)
        # Partial diff and evaluate:
        gx = diff(g, 1, 2)
        gy = diff(g, 1, 1)
        gx = feval(gx, x, y)
        gy = feval(gy, x, y)
        # Determinant of bordered Hessian.
        return -gx .* (gx .* fyy .- gy .* fxy) .+ gy .* (gx .* fxy .- gy .* fxx)
    else
        cheb_error("CHEBFUN:CHEBFUN2:discriminant:badInput", "Invalid input arguments.")
    end
end

"""
    jacobian(f::ChebFun2, g::ChebFun2)

Jacobian determinant of two CHEBFUN2 objects (port of @chebfun2/jacobian.m).
"""
function jacobian(f::ChebFun2, g::ChebFun2)
    # Empty check:
    if isempty(f) || isempty(g)
        return Float64[]
    end
    # Call CHEBFUN2V/JACOBIAN():
    return jacobian(chebfun2v(Any[f, g]))
end

# ----------------------------------------------------------- linear algebra --
"""
    s = eig(f)
    V, D = eig(f; nargout = 2)

Eigenvalues and eigenfunctions of a CHEBFUN2 on a square domain [a b a b]
(port of @chebfun2/eig.m).  If d is an eigenvalue of F with eigenfunction w,
then `int f(x,y) w(x) dx = d w(y)`.
"""
function eig(f::ChebFun2; nargout::Int = 1)
    dom = f.domain
    if dom[1] != dom[3] || dom[2] != dom[4] # domain check
        cheb_error("CHEBFUN:CHEBFUN2:eig:domainerr",
                   "Domain of chebfun2 needs to be in form [a b a b]")
    end
    u, S, v = svd(f; nargout = 3) # SVD of chebfun2
    ev = eigen(Matrix(_sa_mtimes(_sa_mtimes(ctranspose(v), u), S)))   # eig(AB) = eig(BA)
    V = ev.vectors
    D = Matrix(Diagonal(ev.values))
    V = _sa_mtimes(_sa_mtimes(u, S), V) # eigenfunctions
    if nargout > 1
        cols = [V[:, ii] / norm(V[:, ii]) for ii in 1:size(V, 2)] # normalize eigenfunctions
        V = reduce(horzcat, cols)
        return V, D
    else
        return diag(D)
    end
end

"""
    U, H = poldec(f)

Polar decomposition of a CHEBFUN2 (port of @chebfun2/poldec.m): F = U*H,
with U a partial isometry and H Hermitian positive semidefinite.
"""
function poldec(f::ChebFun2; nargout::Int = 2)
    u, S, v = svd(f; nargout = 3) # SVD of chebfun2
    U = mtimes(u, ctranspose(v))
    H = mtimes(mtimes(v, S), ctranspose(v))
    return nargout > 1 ? (U, H) : U
end

# -------------------------------------------------------- integral operators -
"""
    fred(K, v)

Fredholm integral operator with a CHEBFUN2 kernel (port of
@chebfun2/fred.m): `(F*v)(x) = int(K(x,y)*v(y), y=c..d)`.  The result is a
row CHEBFUN.
"""
function fred(K::ChebFun2, v::Union{ChebFun,Function})
    # Empty check:
    isempty(K) && return K
    # Get domain of f:
    dom = K.domain
    # Get the low rank representation for f:
    cols, D, rows = cdr(K; nargout = 3)
    # Make sure v is a chebfun:
    if v isa Function
        v = chebfun(v, dom[3:4])
    else
        # Check that the domain of the CHEBFUN2 and the CHEBFUN are correct.
        if !domainCheck(v, cols)
            cheb_error("CHEBFUN:CHEBFUN2:fred:domainMismatch",
                       "Domain of CHEBFUN and CHEBFUN2 kernel do not match")
        end
    end
    cols = permutedims(_sa_asmat(mtimes(transpose(cols), v)))
    return _sa_mtimes(_sa_mtimes(cols, D), transpose(rows))
end

"""
    volt(K, v)

Volterra integral operator with a CHEBFUN2 kernel (port of
@chebfun2/volt.m): `f(x) = int(K(x,y) v(y), y=a..x)`.  Returns a row CHEBFUN.
"""
function volt(K::ChebFun2, v::Union{ChebFun,Function})
    # Get the low rank representation for f.
    cols, D, rows = cdr(K; nargout = 3)
    dom = K.domain
    if v isa Function
        # Convert to a CHEBFUN on the right interval.
        v = chebfun(v, dom[3:4])
    end
    # Domain compatibility:
    if !domainCheck(cols, v)
        cheb_error("CHEBFUN:CHEBFUN2:volt:domainMismatch",
                   "Domain of CHEBFUN and CHEBFUN2 kernel do not match.")
    end
    RR = mtimes(rows, D)
    # Cumsum with cols and v:  (This can be sped up.)
    f = chebfun(0, dom[1:2])
    for jj in length(K):-1:1
        CC = cumsum(times(v, cols[:, jj]))
        f = plus(f, times(CC, RR[:, jj]))
    end
    # Transpose to preserve linear algebra:
    return transpose(f)
end

# ------------------------------------------------------------ outerProduct ---
"""
    h = chebfun2_outerProduct(f, g)

The outer product of two CHEBFUN objects (port of the static method
chebfun2.outerProduct): the CHEBFUN2 h(x,y) = f(y) g(x).  For internal use;
users are expected to use `f * g'`.
"""
function chebfun2_outerProduct(f, g)
    # Empty check:
    isempty(f) && return ChebFun2()
    # Empty check:
    isempty(g) && return ChebFun2()
    # Check they are both chebfun objects
    if !(f isa Union{ChebFun,Quasimatrix}) || !(g isa Union{ChebFun,Quasimatrix})
        cheb_error("CHEBFUN:CHEBFUN2:outerProduct:badInputs",
                   "Outer product must involve two chebfun objects.")
    end
    # Extract out domains:
    fdom = domain(f)
    gdom = domain(g)
    dom = vcat(gdom, fdom)
    h = ChebFun2()
    # Form outerproduct:
    if size(f, 2) == size(g, 1)
        h.cols = f
        h.rows = transpose(g)
        h.pivotValues = ones(Int(size(f, 2)))
        h.domain = dom
    else
        cheb_error("CHEBFUN:CHEBFUN2:outerProduct:sizes",
                   "Sizes not consistent for outer product.")
    end
    return h
end

# ---------------------------------------------------------------- padua ------
"""
    C = chebfun2_paduaVals2coeffs(F, dom = [-1, 1, -1, 1])
    C, V, X, Y = chebfun2_paduaVals2coeffs(F, dom; nargout = 4)

Bivariate Chebyshev coefficients of the Padua interpolant to the data
{X, F}, where X is the Padua grid paduapts(n) (port of the static method
chebfun2.paduaVals2coeffs).  V are the values of the interpolant on an
(n+1)x(n+1) 2nd-kind Chebyshev tensor grid {X, Y}.
"""
function chebfun2_paduaVals2coeffs(f, dom = nothing; nargout::Int = 1)
    # Use matrices for small n, DCTs for large n.
    useFFTwhenNisMoreThan = 100 # This decides to switching point.

    f = vec(collect(f))
    # Find the appropriate n (so that length(paduapts(n)) == length(f):
    m = length(f)
    n = mround(Int, -1.5 + sqrt(0.25 + 2 * m))
    # Compute the Padua points:
    x, idx = paduapts(n; nargout = 2)

    ##%%%%%%%%%%%%%%%%%%%%% COMPUTE CHEBYSHEV COEFFICIENTS  %%%%%%%%%%%%%%%%%%%%%%%%
    # Interpolation weights:
    w = 0 .* x[:, 1] .+ 1 ./ (n * (n + 1))
    idx1 = vec(all(abs.(x) .== 1, dims = 2))
    w[idx1] = 0.5 .* w[idx1]
    idx2 = vec(all(abs.(x) .!= 1, dims = 2))
    w[idx2] = 2 .* w[idx2]

    # Make G: (idx is returned by PADUAPTS()).
    G = zeros(eltype(f) <: Complex ? ComplexF64 : Float64, size(idx))
    G[idx] = 4 .* w .* f

    # Compute bivariate coefficients:
    local Tn1
    if n < useFFTwhenNisMoreThan
        # Use Matrices:
        Tn1 = cos.(collect(0:n) * transpose(collect(0:n)) .* pi ./ n)
        Tn2 = cos.(collect(0:n+1) * transpose(collect(0:n+1)) .* pi ./ (n + 1))
        C = Tn2 * G * Tn1
    else
        # Use DCT:
        dct = c -> coeffs2vals(ChebTech2, c)
        C = rotl90(dct(permutedims(dct(permutedims(G)))), 2)
    end

    # Modify a few entries:
    C[1, :] = 0.5 .* C[1, :]
    C[:, 1] = 0.5 .* C[:, 1]
    C[1, end] = 0.5 * C[1, end]
    C = C[1:end-1, :]

    # Take upper-left triangular part: (equivalent to C = fliplr(triu(fliplr(C))))
    C = triu(C[:, end:-1:1])
    C = C[:, end:-1:1]

    if nargout < 2
        # No need to go any further!
        return C
    end

    ##%%%%%%%%%%%%%%%%%%%%%%%% EVALUATE ON A TENSOR GRID %%%%%%%%%%%%%%%%%%%%%%%%%%%
    # Evaluate on a tensor product grid:
    if n < useFFTwhenNisMoreThan
        # Use Matrices:
        V = Tn1 * C * Tn1
    else
        # Use DCT:
        dct = c -> coeffs2vals(ChebTech2, c)
        V = dct(permutedims(dct(permutedims(C))))
    end

    if nargout < 3
        # No need to go any further!
        return C, V
    end

    # Return the tensor product grid:
    if dom === nothing
        dom = [-1, 1, -1, 1]
    end
    xnp1 = chebpts(n + 1, dom[1:2])
    ynp1 = chebpts(n + 1, dom[3:4])
    X, Y = _sa_meshgrid(xnp1, ynp1)
    return C, V, X, Y
end

# ------------------------------------------------------- coordinate maps -----
"""
    x, y = pol2cart(th, r)

Transform polar to Cartesian coordinates for CHEBFUN2 objects (port of
@chebfun2/pol2cart.m).
"""
function pol2cart(th::ChebFun2, r)
    # Polar coordinates:
    x = times(r, cos(th))
    y = times(r, sin(th))
    return x, y
end
pol2cart(th, r::ChebFun2) = (times(r, cos.(th)), times(r, sin.(th)))
pol2cart(th::ChebFun2, r::ChebFun2) = (times(r, cos(th)), times(r, sin(th)))

"""
    x, y, z = sph2cart(th, phi, r)

Transform spherical to Cartesian coordinates for CHEBFUN2 objects (port of
@chebfun2/sph2cart.m).
"""
function sph2cart(th::ChebFun2, phi, r)
    # Spherical coordinates:
    z = times(r, sin(phi))
    rcos = times(r, cos(phi))
    x = times(rcos, cos(th))
    y = times(rcos, sin(th))
    return x, y, z
end

"""
    F = sphere(r)                     # a CHEBFUN2V
    x, y, z = sphere(r; nargout = 3)

Spherical surface of radius r(th, phi), th in [0, pi], phi in [0, 2pi]
(port of @chebfun2/sphere.m, without the plotting).
"""
function sphere(r::ChebFun2; nargout::Int = 1)
    # Sphere with radius r(th, phi).
    dom = [0, pi, 0, 2 * pi]
    th = chebfun2((th, phi) -> th, dom)
    phi = chebfun2((th, phi) -> phi, dom)
    x = times(times(r, sin(th)), cos(phi))
    y = times(times(r, sin(th)), sin(phi))
    z = times(r, cos(th))
    if nargout <= 1
        # Construct a CHEBFUN2V object:
        return vertcat(x, y, z)
    else
        return x, y, z
    end
end

"""
    F = ellipsoid(a, b, c)            # a CHEBFUN2V
    x, y, z = ellipsoid(a, b, c; nargout = 3)

Ellipsoid-like surface with semi axis lengths a(th,phi), b(th,phi),
c(th,phi) on [0, pi] x [0, 2pi] (port of @chebfun2/ellipsoid.m, without the
plotting).
"""
function ellipsoid(a::ChebFun2, b, c; nargout::Int = 1)
    # ELLIPSOID with axis lengths a(th,phi), b(th,phi), c(th,phi).
    dom = [0, pi, 0, 2 * pi]
    th = chebfun2((th, phi) -> th, dom)
    phi = chebfun2((th, phi) -> phi, dom)
    x = times(times(a, sin(th)), cos(phi))
    y = times(times(b, sin(th)), sin(phi))
    z = times(c, cos(th))
    if nargout <= 1
        return vertcat(x, y, z)
    else
        return x, y, z
    end
end

"""
    G = potential(f)

2D vector potential of a CHEBFUN2: a CHEBFUN2V G with two components such
that F = curl(G) (port of @chebfun2/potential.m).
"""
function potential(f::ChebFun2)
    # Empty check:
    isempty(f) && return ChebFun2v()
    dom = f.domain
    x = chebfun2((x, y) -> x, dom)
    y = chebfun2((x, y) -> y, dom)
    # One can show that:
    #      f(x,y) = dQ/dx - dP/dy,
    # where Q = x.*S(x,y), P = -y.*S(x,y), and
    #      S(x,y) = integral( s.*f(s.*x,s.*y), [0 1] )
    S = (xv, yv) -> sum(chebfun(s -> feval(f, s * xv, s * yv) * s, [0, 1]))
    S = chebfun2(S, dom, "vectorize")
    Q = times(x, S)
    P = times(uminus(y), S)
    return vertcat(P, Q)
end

# ---------------------------------------------------------------- sumdisk ----
"""
    I = sumdisk(f)

Double integral of a CHEBFUN2 over the unit disk (port of
@chebfun2/sumdisk.m), computed from the bivariate Chebyshev coefficients;
for other rectangles the result is scaled appropriately.
"""
function sumdisk(f::ChebFun2)
    # Empty check:
    isempty(f) && return 0.0

    # If f is a trigfun2, convert it to a chebfun2
    Domainf = f.domain
    colsTechf = get(f.cols.funs[1], "tech")
    if colsTechf == TrigTech
        # not as clean as we would like
        f = chebfun2((x, y) -> feval(f, x, y), Domainf, "vectorize")
    end

    # Extract even-index Chebyshev coefficients
    coeffs = _sa_asmat(chebcoeffs2(f))
    coeffs = coeffs[1:2:end, 1:2:end]
    nRow, nCol = size(coeffs)

    # Entries on the main diagonal
    if nRow == 1
        CoeffsDiag0 = coeffs[1:1, 1]
        Diag0Int = [pi]
    elseif nCol == 1
        CoeffsDiag0 = coeffs[1:1, 1]
        Diag0Int = [pi]
    else    # nRow > 1 and nCol > 1
        # Extract 0 diagonal of the coeff matrix
        CoeffsDiag0 = diag(coeffs, 0)
        Diag0Length = length(CoeffsDiag0)
        # Compute the integral of T_i(x)T_j(y) over the unit disk for the
        # appropriate i,j
        kVec = 2 .* collect(0:(Diag0Length-1))
        Diag0Int = (pi .* mpower.(-1.0, kVec ./ 2)) ./ (2 .- 2 .* kVec .^ 2)
        Diag0Int[1] = pi
    end

    # Entries on the +2 diagonal
    if nCol == 1
        CoeffsDiag2 = [0.0]
        Diag2Int = [0.0]
    else   # nCol > 1
        if nRow == 1
            CoeffsDiag2 = coeffs[1:1, 2]
            Diag2Int = [-pi / 2]
        else        # nRow > 1
            CoeffsDiag2 = diag(coeffs, 1)
            Diag2Length = length(CoeffsDiag2)
            kVec = 2 .* collect(0:(Diag2Length-1))
            Diag2Int = (pi .* mpower.(-1.0, 1 .+ kVec ./ 2)) ./ (4 .* kVec .+ 4)
            Diag2Int[1] = -pi / 2
        end
    end

    # Entries on the -2 diagonal
    CoeffsDiagm2 = [0.0]
    Diagm2Int = [0.0]
    if nRow == 1
        CoeffsDiagm2 = [0.0]
        Diagm2Int = [0.0]
    else   # nRow > 1
        if nCol == 1
            # (MATLAB assigns CoeffsDiag2 here, leaving CoeffsDiagm2 undefined
            # unless set above; reproduced as is.)
            CoeffsDiag2 = coeffs[3:3, 1]
            Diagm2Int = [-pi / 2]
        else        # nRow > 1
            CoeffsDiagm2 = diag(coeffs, -1)
            Diagm2Length = length(CoeffsDiagm2)
            kVec = 2 .* collect(0:(Diagm2Length-1))
            Diagm2Int = (pi .* mpower.(-1.0, 1 .+ kVec ./ 2)) ./ (4 .* kVec .+ 4)
            Diagm2Int[1] = -pi / 2
        end
    end

    # Sum up all the terms
    I = dot(Diag0Int, CoeffsDiag0) + dot(Diag2Int, CoeffsDiag2) +
        dot(Diagm2Int, CoeffsDiagm2)

    # Rescale the integral for non-default domain
    if any(Domainf .!= [-1, 1, -1, 1])
        I = I * (Domainf[2] - Domainf[1]) * (Domainf[4] - Domainf[3]) / 4
    end
    return I
end

# ---------------------------------------------------------------- display ----
"""
    show(io, F::ChebFun2)

Display a CHEBFUN2 (port of @chebfun2/disp.m and display.m).
"""
function Base.show(io::IO, F::ChebFun2)
    # Get display style and remove trivial empty CHEBFUN2 case.
    if isempty(F)
        print(io, "    empty chebfun2")
        return
    end
    # Get information that we want to display:
    dom = F.domain                            # Domain
    len = length(F)                           # Numerical rank
    xx, yy = _sa_meshgrid(dom[1:2], dom[3:4])
    vals = vec(transpose(feval(F, xx, yy)))   # Corner values
    vscl = vscale(F)                          # vertical scale
    # Check underlying tech is a TRIGTECH:
    techCol = get(F.cols.funs[1], "tech")
    techRow = get(F.rows.funs[1], "tech")
    # Display the information:
    if techCol == TrigTech && techRow == TrigTech
        println(io, "   chebfun2 object  (trig)")
    elseif techRow == TrigTech
        println(io, "   chebfun2 object  (trig in x)")
    elseif techCol == TrigTech
        println(io, "   chebfun2 object  (trig in y)")
    else
        println(io, "   chebfun2 object")
    end
    println(io, "       domain                 rank       corner values")
    if isreal(vals)
        @printf(io, "[%4.2g,%4.2g] x [%4.2g,%4.2g]   %6i     [%4.2g %4.2g %4.2g %4.2g]\n",
                dom[1], dom[2], dom[3], dom[4], len, real(vals[1]), real(vals[2]),
                real(vals[3]), real(vals[4]))
    else
        @printf(io, "[%4.2g,%4.2g] x [%4.2g,%4.2g]   %6i     [  complex values  ]\n",
                dom[1], dom[2], dom[3], dom[4], len)
    end
    @printf(io, "vertical scale = %3.2g ", vscl)
end
Base.show(io::IO, ::MIME"text/plain", F::ChebFun2) = show(io, F)
