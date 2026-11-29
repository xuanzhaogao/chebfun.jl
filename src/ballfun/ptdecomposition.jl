# Port of @ballfunv/PT2ballfunv.m, PTdecomposition.m and
# HelmholtzDecomposition.m.

# ---------------------------------------------------------------- PT2ballfunv --
"""
    v = ballfunv_PT2ballfunv(P, T)
    Pv, Tv = ballfunv_PT2ballfunv(P, T; nargout = 2)

Poloidal-toroidal to BALLFUNV (port of the static method
`ballfunv.PT2ballfunv`).

Returns the vector field v = curl(curl(r P)) + curl(r T) defined by the
poloidal and toroidal scalars P and T (BALLFUN objects).  With nargout = 2,
returns the poloidal part curl(curl(r P)) and the toroidal part curl(r T).
"""
function ballfunv_PT2ballfunv(P::BallFun, T::BallFun; nargout::Int = 1)
    # Compute the poloidal and toroidal parts
    Pv = curl(_ballfun_rcurl(P))
    Tv = _ballfun_rcurl(T)
    if nargout <= 1
        return Pv + Tv
    elseif nargout == 2
        return Pv, Tv
    else
        cheb_error("BALLFUNV:PT2ballfunv:unknown",
                   "Undefined function 'PT2ballfunv' for $(nargout) output arguments")
    end
end

# curl(r P) where r = (x, y, z) (rcurl in PT2ballfunv.m).
function _ballfun_rcurl(P::BallFun)
    if isempty(P)
        return BallFunv()
    end

    m, n, p = size(P)

    # Expand the size of the coefficients
    n_tilde = n
    p_tilde = p + mod(p, 2)
    n_tilde = n_tilde + 2
    p_tilde = p_tilde + 2

    Pexp = coeffs3(P, m, n_tilde, p_tilde)

    # Multiplication matrices
    MsinL = trigspec_multmat(n_tilde, [0.5im; 0; -0.5im])
    McosL = trigspec_multmat(n_tilde, [0.5; 0; 0.5])
    MsinT = trigspec_multmat(p_tilde, [0.5im; 0; -0.5im])
    McosT = trigspec_multmat(p_tilde, [0.5; 0; 0.5])

    # Derivatives in lambda and theta
    Pl = Pexp .* reshape(im .* collect(-(n_tilde ÷ 2):cld(n_tilde, 2)-1), 1, n_tilde, 1)
    Pt = Pexp .* reshape(im .* collect(-(p_tilde ÷ 2):cld(p_tilde, 2)-1), 1, 1, p_tilde)

    # Permute
    Pl = permutedims(Pl, (2, 3, 1))
    Pt = permutedims(Pt, (2, 3, 1))

    Vx = zeros(ComplexF64, n_tilde, p_tilde, m)
    Vy = zeros(ComplexF64, n_tilde, p_tilde, m)
    Vz = -Pl

    for k in 1:m
        Vx[:, :, k] = _ballfun_sprdivide(McosL * Pl[:, :, k] * transpose(McosT), transpose(MsinT)) +
                      MsinL * Pt[:, :, k]
        Vy[:, :, k] = _ballfun_sprdivide(MsinL * Pl[:, :, k] * transpose(McosT), transpose(MsinT)) -
                      McosL * Pt[:, :, k]
    end

    # Permute back
    Vx = permutedims(Vx, (3, 1, 2))
    Vy = permutedims(Vy, (3, 1, 2))
    Vz = permutedims(Vz, (3, 1, 2))

    Vx = ballfun(Vx, "coeffs")
    Vy = ballfun(Vy, "coeffs")
    Vz = ballfun(Vz, "coeffs")
    return ballfunv(Vx, Vy, Vz)
end

# ---------------------------------------------------------- PTdecomposition --
"""
    P, T = PTdecomposition(v)

Poloidal-toroidal decomposition of a divergence-free BALLFUNV (port of
@ballfunv/PTdecomposition.m): v = curl(curl(r P)) + curl(r T).  A warning
is issued if v is not divergence-free.

See also `ballfunv_PT2ballfunv`.
"""
function PTdecomposition(v::BallFunv)
    # Check that v is not empty
    if isempty(v)
        isVempty = true
    else
        isVempty = any(isempty, v.comp)
    end
    if isVempty
        cheb_error("BALLFUNV:PTdecomposition:input",
                   "ballfunv must not have an empty component")
    end

    # Warning if the vector field is not divergence-free
    if norm(div(v)) > 1e-8
        cheb_warn("CHEBFUN:BALLFUN:PTdecomposition:",
                  "the vector field is not divergence-free")
    end

    # Get the discretization
    S = vec(maximum(size(v); dims = 1))
    m = S[1] + 1
    n = S[2] + 2
    p = S[3] + 6

    # Define the useful matrices
    Mr = ultraS_multmat(m, [0; 1], 0)
    MsinL = trigspec_multmat(n, [0.5im; 0; -0.5im])
    McosL = trigspec_multmat(n, [0.5; 0; 0.5])
    DF1L = im .* spdiagm(0 => Float64.(collect(-(n ÷ 2):(n ÷ 2))[1:n]))
    MsinT = trigspec_multmat(p, [0.5im; 0; -0.5im])
    Msin2T = trigspec_multmat(p, [-0.25; 0; 0.5; 0; -0.25])
    McossinT = trigspec_multmat(p, [0.25im; 0; 0; 0; -0.25im])
    Msin2cosT = trigspec_multmat(p, [-0.125; 0; 0.125; 0; 0.125; 0; -0.125])
    Msin3T = trigspec_multmat(p, [-0.125im; 0; 0.375im; 0; -0.375im; 0; 0.125im])
    DF1T = im .* spdiagm(0 => Float64.(collect(-(p ÷ 2):(p ÷ 2))[1:p]))

    # Get the coefficients
    Vx, Vy, Vz = v.comp
    Vx = coeffs3(Vx, m, n, p)
    Vy = coeffs3(Vy, m, n, p)
    Vz = coeffs3(Vz, m, n, p)

    # Permute the coefficients
    Vx = permutedims(Vx, (2, 3, 1))
    Vy = permutedims(Vy, (2, 3, 1))
    Vz = permutedims(Vz, (2, 3, 1))

    # Compute the right-hand sides of the PT equations
    RhsP = zeros(ComplexF64, size(Vx))
    RhsT = zeros(ComplexF64, size(Vx))
    for k in 1:m
        RhsP[:, :, k] = (-McosL) * Vx[:, :, k] * transpose(Msin3T) -
                        MsinL * Vy[:, :, k] * transpose(Msin3T) -
                        Vz[:, :, k] * transpose(Msin2cosT)
        RhsT[:, :, k] = MsinL * Vx[:, :, k] * transpose(MsinT) * transpose(DF1T) * transpose(MsinT) +
                        DF1L * McosL * Vx[:, :, k] * transpose(McossinT) -
                        McosL * Vy[:, :, k] * transpose(MsinT) * transpose(DF1T) * transpose(MsinT) +
                        DF1L * MsinL * Vy[:, :, k] * transpose(McossinT) -
                        DF1L * Vz[:, :, k] * transpose(Msin2T)
    end

    # Permute back
    RhsP = permutedims(RhsP, (3, 1, 2))
    RhsT = permutedims(RhsT, (3, 1, 2))

    # Multiply the RHS of P by r
    for k in 1:p
        RhsP[:, :, k] = Mr * RhsP[:, :, k]
    end

    # Solve the PT equations
    P = _ballfun_PTequation(ballfun(RhsP, "coeffs"))
    T = _ballfun_PTequation(ballfun(RhsT, "coeffs"))
    return P, T
end

# Solve the equation of the poloidal and toroidal scalars (PTequation in
# PTdecomposition.m).
function _ballfun_PTequation(f::BallFun)
    m, n, p = size(f)
    F = f.coeffs
    F = permutedims(F, (3, 1, 2))

    Msin2 = trigspec_multmat(p, [-0.25; 0; 0.5; 0; -0.25])
    DF1 = im .* spdiagm(0 => Float64.(collect(-(p ÷ 2):(p ÷ 2))[1:p]))
    DF2 = trigspec_diffmat(p, 2)
    Mcossin = trigspec_multmat(p, [0.25im; 0; 0; 0; -0.25im])
    Ip = sparse(1.0I, p, p)
    DF2lam = trigspec_diffmat(n, 2)

    # Laplacian in theta
    Lth = Msin2 * DF2 + Mcossin * DF1

    CFS = zeros(ComplexF64, p, m, n)

    # Find the Fourier modes that are nonzero
    ListFourierMode = Int[]
    for k in 1:n
        if mnorm(F[:, :, k], Inf) > 1e-16
            push!(ListFourierMode, k)
        end
    end

    for k in ListFourierMode
        ff = Array{ComplexF64}(F[:, :, k])
        Lthlam = Lth + DF2lam[k, k] * Ip
        if k == n ÷ 2 + 1
            # Impose the mean zero condition
            Lthlam = copy(Lthlam)
            Lthlam[p÷2+1, :] = zeros(p)
            Lthlam[p÷2+1, p÷2+1] = 1
            ff[p÷2+1, :] = zeros(m)
        end
        ListChebyshev = Int[]
        for i in 1:m
            if mnorm(ff[:, i], Inf) > 1e-16
                push!(ListChebyshev, i)
            end
        end
        if !isempty(ListChebyshev)
            CFS[:, ListChebyshev, k] = _ballfun_spsolve(Lthlam, ff[:, ListChebyshev])
        end
    end
    CFS = permutedims(CFS, (2, 3, 1))
    return ballfun(CFS, "coeffs")
end

# --------------------------------------------------- HelmholtzDecomposition --
"""
    f, Ppsi, Tpsi = HelmholtzDecomposition(v)
    f, Ppsi, Tpsi, phi = HelmholtzDecomposition(v; nargout = 4)

Helmholtz-Hodge decomposition of a BALLFUNV (port of
@ballfunv/HelmholtzDecomposition.m).

With three outputs: v = grad(f) + PT2ballfunv(Ppsi, Tpsi), where f is the
solution of a Poisson equation with Neumann boundary conditions.  With four
outputs: v = grad(f) + curl(PT2ballfunv(Ppsi, Tpsi)) + grad(phi), where f
vanishes on the boundary and phi is harmonic.
"""
function HelmholtzDecomposition(v::BallFunv; nargout::Int = 3)
    # Check that v is not empty
    if isempty(v)
        isVempty = true
    else
        isVempty = any(isempty, v.comp)
    end
    if isVempty
        cheb_error("BALLFUNV:HelmholtzDecomposition:input",
                   "ballfunv must not have an empty component")
    end

    if nargout == 3
        return _ballfun_HelmholtzDecomposition_2(v)
    elseif nargout == 4
        return _ballfun_HelmholtzDecomposition_3(v)
    else
        cheb_error("BALLFUNV:HelmholtzDecomposition:unknown",
                   "Undefined function 'HelhmoltzDecomposition' for $(nargout) output arguments")
    end
end

# Two-component form: v = grad(f) + PT2ballfunv(Ppsi, Tpsi).
function _ballfun_HelmholtzDecomposition_2(v::BallFunv)
    # Compute the divergence of v
    div_v = div(v)
    m, n, p = size(div_v)
    m = max(m, 5); n = max(n, 5); p = max(p, 5)

    # Normal component of v on the boundary
    v_Boundary = _ballfun_ComputeNormalBoundary(v, n, p)

    # Solve the Poisson equation with Neumann boundary conditions
    f = helmholtz(div_v, 0, v_Boundary, m, n, p, "neumann")

    # Divergence-free part
    v_1 = v - grad(f)
    Pv1, Tv1 = PTdecomposition(v_1)
    return f, Pv1, Tv1
end

# Three-component form: v = grad(f) + curl(PT2ballfunv(Ppsi, Tpsi)) + grad(phi).
function _ballfun_HelmholtzDecomposition_3(v::BallFunv)
    # Compute the divergence of v
    div_v = div(v)
    m, n, p = size(div_v)
    m = max(m, 5); n = max(n, 5); p = max(p, 5)

    # Solve the Poisson equation with Dirichlet boundary conditions
    f = helmholtz(div_v, 0, zeros(n, p), m, n, p)

    # Divergence-free part
    v_1 = v - grad(f)

    # Get the discretization
    S = vec(maximum(size(v_1); dims = 1))
    m = S[1]; n = S[2]; p = S[3]
    m = max(m, 5); n = max(n, 5); p = max(p, 5)

    # Normal component of v_1 on the boundary
    v_Boundary = _ballfun_ComputeNormalBoundary(v_1, n, p)

    # Harmonic part
    zero = ballfun(0)
    phi = helmholtz(zero, 0, v_Boundary, m, n, p, "neumann")

    v_2 = v_1 - grad(phi)

    # PT decomposition of the divergence-free part
    Pv, Tv = PTdecomposition(v_2)

    m, n, p = size(Tv)
    m = max(m, 5); n = max(n, 5); p = max(p, 5)

    Ppsi = helmholtz(-Tv, 0, zeros(n, p), m, n, p)
    Tpsi = Pv
    return f, Ppsi, Tpsi, phi
end

# Normal component of v at the boundary r = 1 (Fourier coefficients in
# lambda and theta) (ComputeNormalBoundary in HelmholtzDecomposition.m).
function _ballfun_ComputeNormalBoundary(v::BallFunv, n, p)
    S = size(v)
    mx = S[1, 1]
    my = S[2, 1]
    mz = S[3, 1]
    V = v.comp

    Vx = coeffs3(V[1], mx, n, p)
    Vy = coeffs3(V[2], my, n, p)
    Vz = coeffs3(V[3], mz, n, p)

    # Evaluate at r = 1
    Vx = reshape(msum(reshape(Vx, mx, n * p), 1), n, p)
    Vy = reshape(msum(reshape(Vy, my, n * p), 1), n, p)
    Vz = reshape(msum(reshape(Vz, mz, n * p), 1), n, p)

    MsinL = trigspec_multmat(n, [0.5im; 0; -0.5im])
    McosL = trigspec_multmat(n, [0.5; 0; 0.5])
    MsinT = trigspec_multmat(p, [0.5im; 0; -0.5im])
    McosT = trigspec_multmat(p, [0.5; 0; 0.5])

    return McosL * Vx * transpose(MsinT) + MsinL * Vy * transpose(MsinT) + Vz * transpose(McosT)
end
