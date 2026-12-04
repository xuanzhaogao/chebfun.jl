# Port of the calculus methods of @ballfun: diff, gradient, grad, laplacian,
# lap, sum, sum2, sum3, integral, mean, mean2, mean3, norm.

# ------------------------------------------------------------------- diff ---
"""
    g = diff(f, dim)
    g = diff(f, dim, k)
    g = diff(f, dim, "spherical")
    g = diff(f, dim, k, "spherical")

Derivative of a BALLFUN (port of @ballfun/diff.m).

`diff(f, dim)` is the derivative of f with respect to the Cartesian
coordinate x (dim = 1), y (dim = 2) or z (dim = 3); the default is dim = 1.
`diff(f, dim, k)` is the k-th derivative.  With the "spherical" flag the
derivative is taken with respect to the intrinsic variables r (dim = 1),
lambda (dim = 2) or theta (dim = 3) of the doubled-up function.
"""
function diff(f::BallFun, varargin...)
    if isempty(f)
        return f
    end
    nargin = 1 + length(varargin)

    # Default values:
    dim = 1
    K = 1
    Cart = true

    if nargin == 1
        # Default.
    elseif nargin == 2
        dim = varargin[1]
    elseif nargin == 3 && varargin[2] isa Number
        dim = varargin[1]
        K = varargin[2]
    elseif nargin == 3 && !(varargin[2] isa Number)
        dim = varargin[1]
        Cart = false
    else
        dim = varargin[1]
        K = varargin[2]
        Cart = false
    end

    F = f.coeffs
    for j in 1:Int(K)
        F = _ballfun_onediff(F, Int(dim), Cart)
    end
    return ballfun(F, "coeffs")
end

# Derivative of the coefficient tensor F (onediff in diff.m).
function _ballfun_onediff(F::AbstractArray, dim::Int, Cart::Bool)
    m, n, p = size(F)

    if Cart == false
        # Spherical (intrinsic) derivative
        if dim == 1
            # Differentiation in r: from Chebyshev T to C^(1), then back to T
            DC1 = ultraS_diffmat(m, 1)
            S01 = ultraS_convertmat(m, 0, 0)
            F = reshape(Matrix(S01 \ Matrix(DC1 * reshape(F, m, :))), m, n, :)
        elseif dim == 2
            F = F .* reshape(im .* collect(-(n ÷ 2):cld(n, 2)-1), 1, n, 1)
        else
            F = F .* reshape(im .* collect(-(p ÷ 2):cld(p, 2)-1), 1, 1, p)
        end
    else
        # Expand F: m+2 should be even; and p+2 should be even
        m_tilde = m + mod(m, 2)
        n_tilde = n
        p_tilde = p + mod(p, 2)

        # Add + 2 to the size to have a correct result
        m_tilde = m_tilde + 2
        n_tilde = n_tilde + 2
        p_tilde = p_tilde + 2

        T = eltype(F) <: Complex ? ComplexF64 : Float64
        Fexp = zeros(T, m_tilde, n_tilde, p_tilde)
        Fexp[1:m, n_tilde÷2+1-n÷2:n_tilde÷2+n-n÷2, p_tilde÷2+1-p÷2:p_tilde÷2+p-p÷2] = F

        # Derivatives in the intrinsic variables
        dR = _ballfun_onediff(Fexp, 1, false)
        dLam = _ballfun_onediff(Fexp, 2, false)
        dTh = _ballfun_onediff(Fexp, 3, false)

        # Multiplication matrices
        Mr = ultraS_multmat(m_tilde, [0; 1], 0)
        MsinL = trigspec_multmat(n_tilde, [0.5im; 0; -0.5im])
        McosL = trigspec_multmat(n_tilde, [0.5; 0; 0.5])
        MsinT = trigspec_multmat(p_tilde, [0.5im; 0; -0.5im])
        McosT = trigspec_multmat(p_tilde, [0.5; 0; 0.5])

        dR = Array{ComplexF64}(dR)
        dLam = Array{ComplexF64}(dLam)
        dTh = Array{ComplexF64}(dTh)

        if dim == 1
            # Derivative with respect to x:
            # cos(lam)sin(th)*dr - sin(lam)/(r*sin(th))*dlam + cos(lam)cos(th)/r*dth
            dLam = -reshape(_ballfun_spsolve(Mr, reshape(dLam, m_tilde, :)), m_tilde, n_tilde, :)
            dTh = reshape(_ballfun_spsolve(Mr, reshape(dTh, m_tilde, :)), m_tilde, n_tilde, :)
            for k in 1:p_tilde
                dR[:, :, k] = dR[:, :, k] * McosL
                dLam[:, :, k] = dLam[:, :, k] * transpose(MsinL)
                dTh[:, :, k] = dTh[:, :, k] * transpose(McosL)
            end
            Fexp = reshape(reshape(dR, :, p_tilde) * transpose(MsinT) .+
                           _ballfun_sprdivide(reshape(dLam, :, p_tilde), transpose(MsinT)) .+
                           reshape(dTh, :, p_tilde) * transpose(McosT),
                           m_tilde, n_tilde, p_tilde)
        elseif dim == 2
            # Derivative with respect to y:
            # sin(lam)sin(th)*dr + cos(lam)/(r*sin(th))*dlam + sin(lam)cos(th)/r*dth
            for k in 1:p_tilde
                dR[:, :, k] = dR[:, :, k] * transpose(MsinL)
                dLam[:, :, k] = dLam[:, :, k] * transpose(McosL)
                dTh[:, :, k] = dTh[:, :, k] * transpose(MsinL)
            end
            dLam = reshape(_ballfun_spsolve(Mr, reshape(dLam, m_tilde, :)), m_tilde, n_tilde, :)
            dTh = reshape(_ballfun_spsolve(Mr, reshape(dTh, m_tilde, :)), m_tilde, n_tilde, :)
            Fexp = reshape(reshape(dR, :, p_tilde) * transpose(MsinT) .+
                           _ballfun_sprdivide(reshape(dLam, :, p_tilde), transpose(MsinT)) .+
                           reshape(dTh, :, p_tilde) * transpose(McosT),
                           m_tilde, n_tilde, p_tilde)
        else
            # Derivative with respect to z: cos(th)*dr - sin(th)/r*dth
            dTh = reshape(_ballfun_spsolve(Mr, reshape(dTh, m_tilde, :)), m_tilde, n_tilde, :)
            Fexp = reshape(reshape(dR, :, p_tilde) * transpose(McosT) .-
                           reshape(dTh, :, p_tilde) * transpose(MsinT),
                           m_tilde, n_tilde, :)
        end
        F = Fexp
    end
    return narrowreal(F)
end

# MATLAB A \ B with a sparse matrix A and a dense matrix B.
function _ballfun_spsolve(A::AbstractMatrix, B::AbstractMatrix)
    A = sparse(A)
    if eltype(B) <: Complex && !(eltype(A) <: Complex)
        A = SparseMatrixCSC{ComplexF64}(A)
    elseif eltype(A) <: Complex && !(eltype(B) <: Complex)
        B = Matrix{ComplexF64}(B)
    end
    return A \ Matrix(B)
end
# MATLAB B / A (= (A.' \ B.').') with a sparse matrix A and a dense matrix B.
_ballfun_sprdivide(B::AbstractMatrix, A::AbstractMatrix) =
    permutedims(_ballfun_spsolve(sparse(transpose(A)), permutedims(B)))

# --------------------------------------------------------------- gradient ---
"""
    v = gradient(f)      (also grad(f))

Gradient of a BALLFUN in Cartesian coordinates (port of
@ballfun/gradient.m): the BALLFUNV (df/dx, df/dy, df/dz).
"""
function gradient(f::BallFun)
    Vx = diff(f, 1)
    Vy = diff(f, 2)
    Vz = diff(f, 3)
    return ballfunv(Vx, Vy, Vz)
end
"""    grad(f::BallFun): gradient of a BALLFUN (port of @ballfun/grad.m)."""
grad(f::BallFun) = gradient(f)

# -------------------------------------------------------------- laplacian ---
"""
    g = laplacian(f)     (also lap(f))

Laplacian of a BALLFUN (port of @ballfun/laplacian.m):
`diff(f,1,2) + diff(f,2,2) + diff(f,3,2)`.
"""
laplacian(f::BallFun) = diff(f, 1, 2) + diff(f, 2, 2) + diff(f, 3, 2)
"""    lap(f::BallFun): Laplacian of a BALLFUN (port of @ballfun/lap.m)."""
lap(f::BallFun) = laplacian(f)

# Integrals of the Chebyshev polynomials T_0, ..., T_{m-1} on [-1, 1].
function _ballfun_intcheb(m::Integer)
    IntChebyshev = zeros(1, m)
    for i in 0:m-1
        if mod(i, 4) == 0
            IntChebyshev[i+1] = -1 / (i^2 - 1)
        elseif mod(i, 4) == 1
            IntChebyshev[i+1] = 1 / (i + 1)
        elseif mod(i, 4) == 2
            IntChebyshev[i+1] = -1 / (i^2 - 1)
        else
            IntChebyshev[i+1] = -1 / (i - 1)
        end
    end
    return IntChebyshev
end

# -1i*((-1).^Listp-1)./Listp for the vector Listp (integrals of the Fourier
# modes exp(1i*k*x) on [0, pi]).
_ballfun_inttrig(Listp) = [(-im) * ((-1.0)^k - 1) / k for k in Listp]

# -------------------------------------------------------------------- sum ---
"""
    g = sum(f, dim)

Definite integration of a BALLFUN (port of @ballfun/sum.m).

`sum(f, 1)` integrates f over the radial direction r in [0, 1] (with the
weight r^2) and returns a SPHEREFUN; `sum(f, 2)` integrates over lambda in
[-pi, pi] and `sum(f, 3)` over theta in [0, pi] (with the weight sin(theta))
and return a DISKFUN.
"""
function sum(f::BallFun, dim::Integer = 1)
    if isempty(f)
        if dim == 1
            return spherefun()
        elseif dim == 2 || dim == 3
            return diskfun()
        else
            cheb_error("BALLFUN:sum", "Input arguments not supported")
        end
    end

    m, n, p = size(f)
    m = m + 2
    p = p + 2
    F = coeffs3(f, m, n, p)

    if dim == 1
        # Multiply by r^2
        Mr2 = ultraS_multmat(m, [0.5; 0; 0.5], 0)
        F = reshape(Mr2 * reshape(F, m, :), m, n, p)
        # Integrate over r in [0, 1]
        K = _ballfun_intcheb(m)
        A = zeros(eltype(F) <: Complex ? ComplexF64 : Float64, n, p)
        for i in 1:m
            A = A .+ K[i] .* reshape(F[i, :, :], n, p)
        end
        return spherefun_coeffs2spherefun(permutedims(A))
    elseif dim == 2
        Listp = collect(1:n) .- n ÷ 2 .- 1
        C = _ballfun_inttrig(Listp)
        C[n÷2+1] = 2 * pi
        A = zeros(ComplexF64, m, p)
        for i in 1:n
            A = A .+ C[i] .* reshape(F[:, i, :], m, p)
        end
        return diskfun_coeffs2diskfun(real.(A))
    elseif dim == 3
        # Multiply by sin(th)
        Msin = trigspec_multmat(p, [0.5im; 0; -0.5im])
        F = reshape(reshape(F, :, p) * transpose(Msin), m, n, p)
        Listp = collect(1:p) .- p ÷ 2 .- 1
        C = _ballfun_inttrig(Listp)
        C[p÷2+1] = pi
        A = zeros(ComplexF64, m, n)
        for i in 1:p
            A = A .+ C[i] .* F[:, :, i]
        end
        return diskfun_coeffs2diskfun(real.(A))
    else
        cheb_error("BALLFUN:sum", "Input arguments not supported")
    end
end

# ------------------------------------------------------------------- sum2 ---
"""
    ff = sum2(f, dims)

Double integral of a BALLFUN over two variables (port of @ballfun/sum2.m).

`sum2(f)` = `sum2(f, [2, 3])` integrates over the unit sphere (lambda and
theta) and returns a CHEBFUN in r; `sum2(f, [1, 2])` integrates over r and
lambda and returns a periodic CHEBFUN in theta on [-pi, pi]; `sum2(f, [1, 3])`
integrates over r and theta and returns a periodic CHEBFUN in lambda.
"""
function sum2(f::BallFun, dims = [2, 3])
    if isempty(f)
        return chebfun()
    end
    dims = sort(vec(collect(dims)))
    dim_1 = dims[1]
    dim_2 = dims[2]

    m, n, p = size(f)
    m = m + 2
    p = p + 2
    F = coeffs3(f, m, n, p)

    if dim_1 == 2 && dim_2 == 3
        # Integrate over the sphere
        F = reshape(F[:, n÷2+1, :], m, p)
        Msin = trigspec_multmat(p, [0.5im; 0; -0.5im])
        F = F * transpose(Msin)
        Listp = collect(1:p) .- p ÷ 2 .- 1
        C = _ballfun_inttrig(Listp)
        C[p÷2+1] = pi
        C = 2 * pi .* C
        A = F * C
        return chebfun(A, "coeffs")
    elseif dim_1 == 1 && dim_2 == 2
        # Multiply by r^2
        Mr2 = ultraS_multmat(m, [0.5; 0; 0.5], 0)
        F = reshape(Mr2 * reshape(F, m, :), m, n, p)
        IntChebyshev = _ballfun_intcheb(m)
        F = 2 * pi .* reshape(F[:, n÷2+1, :], m, p)
        A = IntChebyshev * F
        return chebfun(permutedims(A), [-pi, pi], "coeffs", "trig")
    elseif dim_1 == 1 && dim_2 == 3
        # Multiply by r^2
        Mr2 = ultraS_multmat(m, [0.5; 0; 0.5], 0)
        F = reshape(Mr2 * reshape(F, m, :), m, n, p)
        # Multiply by sin(th)
        Msin = trigspec_multmat(p, [0.5im; 0; -0.5im])
        F = reshape(reshape(F, :, p) * transpose(Msin), m, n, p)
        IntChebyshev = _ballfun_intcheb(m)
        Listp = collect(1:p) .- p ÷ 2 .- 1
        IntTheta = _ballfun_inttrig(Listp)
        IntTheta[p÷2+1] = pi
        F = permutedims(F, (1, 3, 2))
        A = zeros(ComplexF64, n, 1)
        for k in 1:n
            A[k] = (IntChebyshev * F[:, :, k] * IntTheta)[1]
        end
        return chebfun(narrowreal(A), [-pi, pi], "coeffs", "trig")
    else
        cheb_error("BALLFUN:sum2", "Input arguments not supported")
    end
end

# ------------------------------------------------------------------- sum3 ---
"""
    I = sum3(f)

Triple integral of a BALLFUN over the unit ball (port of @ballfun/sum3.m).
"""
function sum3(f::BallFun, varargin...)
    if isempty(f)
        return Float64[]
    end

    m, n, p = size(f)
    m = m + 2
    p = p + 2
    F = coeffs3(f, m, n, p)
    # Extract the 0-th Fourier mode in lambda
    F = reshape(F[:, n÷2+1, :], m, p)

    # Expand F
    F = [zeros(m, 1) F zeros(m, 1); zeros(2, p + 2)]
    m = m + 2
    p = p + 2

    # Multiplication matrices by sin(th) and r^2
    Msin = trigspec_multmat(p, [0.5im; 0; -0.5im])
    Mr2 = ultraS_multmat(m, [0.5; 0; 0.5], 0)
    F = Mr2 * F * transpose(Msin)

    # Integrate over r
    IntChebyshev = _ballfun_intcheb(m)

    # Integrate over theta
    Listp = collect(1:p) .- p ÷ 2 .- 1
    IntTheta = _ballfun_inttrig(Listp)
    IntTheta[p÷2+1] = pi
    IntTheta = 2 * pi .* IntTheta

    if !isempty(varargin)
        IntChebyshev = reshape([(-1.0)^k for k in 0:m-1], 1, m) .* IntChebyshev
    end

    I = (IntChebyshev * F * IntTheta)[1]
    if f.isReal
        I = real(I)
    end
    return I
end

# --------------------------------------------------------------- integral ---
"""
    I = integral(f::BallFun)

Integral of a BALLFUN over the unit ball (port of @ballfun/integral.m):
`sum3(f)`.
"""
integral(f::BallFun) = sum3(f)

# ------------------------------------------------------------------- mean ---
"""
    s = mean(f, dim)

Average of a BALLFUN over one variable (port of @ballfun/mean.m): `sum(f,
dim)` divided by the measure of the direction (r^2 dr on [0,1]: 1/3; lambda:
2*pi; sin(theta) dtheta on [0,pi]: 2).
"""
function mean(f::BallFun, dim::Integer = 1)
    s = sum(f, dim)
    if dim == 1
        return s * 3
    elseif dim == 2
        return s / (2 * pi)
    elseif dim == 3
        return s / 2
    else
        cheb_error("CHEBFUN:BALLFUN:mean:dim", "Unrecognized input.")
    end
end

"""
    s = mean2(f, dims)

Average of a BALLFUN over two variables (port of @ballfun/mean2.m).
"""
function mean2(f::BallFun, dims = [2, 3])
    s = sum2(f, dims)
    dims = sort(vec(collect(dims)))
    dim_1 = dims[1]
    dim_2 = dims[2]
    if dim_1 == 2 && dim_2 == 3
        return s / (4 * pi)
    elseif dim_1 == 1 && dim_2 == 2
        return 3 * s / (2 * pi)
    elseif dim_1 == 1 && dim_2 == 3
        return 3 * s / 2
    else
        cheb_error("CHEBFUN:BALLFUN:mean2:dim", "Unrecognized input.")
    end
end

"""
    m = mean3(f)

Average of a BALLFUN over the unit ball (port of @ballfun/mean3.m).
"""
mean3(f::BallFun) = sum3(f) * 3 / (4 * pi)

# ------------------------------------------------------------------- norm ---
"""
    nm = norm(f::BallFun)

L2 norm of a BALLFUN on the unit ball (port of @ballfun/norm.m).
"""
function norm(f::BallFun)
    if isempty(f)
        return Float64[]
    end
    m, n, p = size(f)
    F = coeffs3(f, 2 * m, 2 * n, 2 * p)
    Vals = coeffs2vals(BallFun, F)
    G = Vals .* conj.(Vals)
    g = vals2coeffs(BallFun, G)
    g = ballfun(g, "coeffs")
    return sqrt(abs(sum3(g)))
end
