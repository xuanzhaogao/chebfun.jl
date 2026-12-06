# Port of @ballfun/helmholtz.m and @ballfun/poisson.m.

"""
    u = helmholtz(f, K, BC, m)
    u = helmholtz(f, K, BC, m, n, p)
    u = helmholtz(f, K, BC, m, n, p, "neumann")
    u = helmholtz(f, K, BC, m, "neumann")

Helmholtz solver with Dirichlet or Neumann boundary conditions (port of
@ballfun/helmholtz.m).

`helmholtz(f, K, BC, m, n, p)` is the solution to the Helmholtz equation
lap(u) + K^2 u = f with Dirichlet boundary data u(1,lambda,theta) =
BC(lambda,theta) given by a function of (lambda, theta) (or of (x, y, z) on
the unit sphere), a SPHEREFUN, or an n x p matrix of Fourier coefficients.
The discretization uses an m x n x p Chebyshev--Fourier--Fourier tensor
(n = p = m if they are not given).  With the flag "neumann", BC are Neumann
boundary data du/dr(1,lambda,theta) = BC(lambda,theta).

See also `poisson`.
"""
Base.@nospecializeinfer function helmholtz(f::BallFun, K, @nospecialize(BC), m, varargin...)
    # Empty check:
    if isempty(f)
        return f
    end
    nargin = 4 + length(varargin)

    # Check if the boundary condition is Neumann
    isNeumann = any(a -> _ballfun_streq(a, "neumann"), varargin)

    if nargin > 4 && varargin[1] isa Number
        n = varargin[1]
    else
        n = m
    end
    if nargin > 5 && varargin[2] isa Number
        p = varargin[2]
    else
        p = m
    end
    m = Int(m); n = Int(n); p = Int(p)

    # If Neumann conditions, m must be odd
    if isNeumann
        m = m + 1 - mod(m, 2)
    end

    # Get the coeffs of the ballfun function F(r,lam,th), lam is the
    # azimuthal variable in [-pi,pi] and theta the polar variable in [0,pi]
    F = coeffs3(f, m, n, p)

    # Permute lambda and theta
    F = permutedims(F, (1, 3, 2))

    # Construct useful spectral matrices:
    DC2 = ultraS_diffmat(m, 2)
    S12 = ultraS_convertmat(m, 1, 1)
    Mr = ultraS_multmat(m, [0; 1], 1)
    Mr2 = ultraS_multmat(m, [0.5; 0; 0.5], 2)
    DC1 = ultraS_diffmat(m, 1)
    Msin2 = trigspec_multmat(p, [-0.25; 0; 0.5; 0; -0.25])
    Ip = sparse(1.0I, p, p)
    S02 = ultraS_convertmat(m, 0, 1)
    DF2 = trigspec_diffmat(p, 2)
    Mcossin = trigspec_multmat(p, [0.25im; 0; 0; 0; -0.25im])
    DF1 = trigspec_diffmat(p, 1)

    # Boundary conditions
    BC1, BC2, bc = _ballfun_ComputeBoundary(BC, m, n, p, isNeumann)

    # The callback-independent solve uses the concrete sample and matrix types.
    spectral = (; DC2, S12, Mr, Mr2, DC1, Msin2, Ip, S02, DF2, Mcossin, DF1)
    return _ballfun_helmholtz_solve(K, F, BC1, BC2, bc, m, n, p, isNeumann, spectral)
end

function _ballfun_helmholtz_solve(K, F, BC1, BC2, bc, m, n, p, isNeumann, spectral)
    (; DC2, S12, Mr, Mr2, DC1, Msin2, Ip, S02, DF2, Mcossin, DF1) = spectral

    # Solution coefficients
    CFS = zeros(ComplexF64, m, p, n)

    # Write the Helmholtz equation in the (r, theta) variables
    if abs(K) > 1
        Lr = Mr2 * DC2 / K^2 + 2 * S12 * Mr * DC1 / K^2 + Mr2 * S02
    else
        Lr = Mr2 * DC2 + 2 * S12 * Mr * DC1 + K^2 * Mr2 * S02
    end
    Lth = Msin2 * DF2 + Mcossin * DF1

    # Impose the boundary conditions: remove columns 2 and 3 of the operators
    D = bc[:, 2:3]
    bc = bc[:, 2:3] \ bc
    myS02 = S02
    c1 = Matrix(myS02[:, 2:3])
    c2 = Matrix(Lr[:, 2:3])
    myS02 = Matrix(myS02) - Matrix(myS02[:, 2:3]) * bc
    Lr = Matrix(Lr) - Matrix(Lr[:, 2:3]) * bc

    # Find the Fourier modes that are nonzero
    ListFourierMode = Int[]
    for k in 1:n
        if mnorm(F[:, :, k], Inf) > 1e-16 || mnorm(BC1[k, :], Inf) > 1e-16 ||
           mnorm(BC2[k, :], Inf) > 1e-16
            push!(ListFourierMode, k)
        end
    end

    shift = n ÷ 2 + 1

    # Loop over the Fourier modes in lambda
    for k in ListFourierMode
        # Boundary conditions for this mode
        BCk = D \ [transpose(BC1[k, :]); transpose(BC2[k, :])]
        if k == n ÷ 2 + 1 && K == 0 && isNeumann
            # The zeroth mode of the Neumann problem: solve in the Legendre
            # basis in cos(theta) (the problem is decoupled)
            ff = narrowreal(Matrix(Mr2 * S02 * F[:, :, k]))

            # Convert to Legendre coefficients in cos(theta)
            p_tilde = max(2 * p - 2, 1)
            Xchebvals = zeros(eltype(ff), p_tilde, m)
            rows = p_tilde÷2+1-p÷2:p_tilde÷2+p-p÷2
            Xchebvals[rows, :] = transpose(ff)
            Xchebvals = coeffs2vals(TrigTech, Xchebvals)
            ff = chebvals2legcoeffs(Xchebvals[1:p, :])
            ff = Matrix{ComplexF64}(ff)

            # Boundary conditions
            BCk = narrowreal(BCk)
            Xchebvals = zeros(eltype(BCk), p_tilde, 2)
            Xchebvals[rows, :] = transpose(BCk)
            Xchebvals = coeffs2vals(TrigTech, Xchebvals)
            BCLeg = chebvals2legcoeffs(Xchebvals[1:p, :])

            XLeg = zeros(ComplexF64, p, m)
            cols = [1; collect(4:m)]
            for j in 1:p
                A = Lr - j * (j - 1) * myS02
                c3 = c2 - j * (j - 1) * c1
                ff[j, :] = ff[j, :] - c3 * BCLeg[j, :]
                if j > 1
                    X = A[1:end-2, cols] \ ff[j, 1:end-2]
                else
                    X = A[1:end-3, 4:end] \ ff[j, 1:end-3]
                    X = [0; X]
                end
                col = BCLeg[j, :] - bc[:, cols] * X
                XLeg[j, :] = [X[1]; col; X[2:end]]
            end
            Xchebvals = legcoeffs2chebvals(XLeg)
            Xfourier = vals2coeffs(TrigTech, [Xchebvals; reverse(Xchebvals[2:end-1, :]; dims = 1)])
            CFS[:, :, k] = transpose(Xfourier[rows, :])
        else
            # Operator in theta for this mode
            A = Lth - (k - shift)^2 * Ip
            ff = Mr2 * S02 * F[:, :, k] * transpose(Msin2)
            if abs(K) > 1
                A = A / K^2
                ff = ff / K^2
            end
            ff = ff - c1 * BCk * transpose(A) - c2 * BCk * transpose(Msin2)
            cols = [1; collect(4:m)]
            # Solve the Sylvester equation
            X = chebop2_bartelsStewart(Lr[1:end-2, cols], Msin2, myS02[1:end-2, cols], A,
                                       ff[1:end-2, :], 0, 0)
            col = BCk - bc[:, cols] * X
            CFS[:, :, k] = [X[1:1, :]; col; X[2:end, :]]
        end
    end
    # Permute lambda and theta
    CFS = permutedims(CFS, (1, 3, 2))
    return ballfun(CFS, "coeffs")
end

# Compute the boundary conditions (Fourier coefficients in lambda and theta)
# and the boundary rows (ComputeBoundary in helmholtz.m).
Base.@nospecializeinfer function _ballfun_ComputeBoundary(@nospecialize(BC), m, n, p, isNeumann)
    if BC isa Function
        if !applicable(BC, 0.0, 0.0) && applicable(BC, 0.0, 0.0, 0.0)
            # BC is a function of (x, y, z) on the unit sphere
            BC0 = BC
            BC = _ballfun_cartesianBC(BC0)
        end
        # Evaluate BC on a grid
        th = pi .* trigpts(p)
        lam = pi .* trigpts(n)
        BC1 = _ballfun_sampleBC(BC, lam, th)
        BC1 = narrowreal(_tofloatarr(BC1))
        # Convert to Fourier coefficients
        BC1 = permutedims(vals2coeffs(TrigTech, permutedims(vals2coeffs(TrigTech, BC1))))
    elseif nameof(typeof(BC)) === :SphereFun
        BC1 = permutedims(coeffs2(BC, n, p))
    else
        BC = BC isa Number ? fill(BC, 1, 1) : BC
        BC1 = alias(TrigTech, permutedims(alias(TrigTech, permutedims(BC), p)), n)
    end

    if !isNeumann
        # Dirichlet: u(1) = BC and u(-1) is the doubled-up value
        BC2 = reshape([(-1.0)^(j - p ÷ 2 - 1) for j in 1:p], 1, p) .* BC1
        bc1 = ones(1, m)
        bc2 = reshape([(-1.0)^k for k in 0:m-1], 1, m)
    else
        # Neumann: du/dr(1) = BC
        BC2 = reshape([(-1.0)^(j - p ÷ 2) for j in 1:p], 1, p) .* BC1
        bc1 = reshape(Float64.(collect(0:m-1)) .^ 2, 1, m)
        bc2 = reshape([(-1.0)^k for k in 1:m], 1, m) .* bc1
    end
    bc = [bc1; bc2]
    return BC1, BC2, bc
end
_ballfun_cartesianBC(BC::F) where {F} =
    (lam, th) -> BC(cos(lam) * sin(th), sin(lam) * sin(th), cos(th))

@noinline function _ballfun_sampleBC(BC::F, lam, th) where {F}
    return [_ballfun_evalbc(BC, lam[i], th[j]) for i in eachindex(lam), j in eachindex(th)]
end

_ballfun_evalbc(BC, lam, th) = (v = BC(lam, th); v isa AbstractArray ? first(v) : v)
_ballfun_evalbc(BC::VecOp, lam, th) = (v = BC.f(lam, th); v isa AbstractArray ? first(v) : v)

"""
    u = poisson(f, BC, m, ...)

Poisson solver with Dirichlet or Neumann boundary conditions (port of
@ballfun/poisson.m): `helmholtz(f, 0, BC, m, ...)`.

See also `helmholtz`.
"""
poisson(f::BallFun, @nospecialize(varargin...)) = helmholtz(f, 0, varargin...)
