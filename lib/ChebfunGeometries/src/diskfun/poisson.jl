# Ports of the static methods diskfun.poisson, diskfun.helmholtz and
# diskfun.harmonic.

"""
    u = diskfun_poisson(f, bc, n)
    u = diskfun_poisson(f, bc, m, n)

Fast Poisson solver with Dirichlet boundary conditions for the disk (port of
the static method diskfun.poisson): solves laplacian(u) = f on the unit
disk, which in polar coordinates (theta, r) is

    r^2 u_rr + r u_r + u_{theta theta} = r.^2 * f,

discretized on an n x n (or m x n) grid in polar coordinates (n must be
even), with u(theta, 1) = bc(theta).  `f` may be a function of (theta, r),
a DISKFUN, or a matrix of Fourier-Chebyshev coefficients; `bc` a function of
theta (or a CHEBFUN).  The solution is returned as a DISKFUN.

Example: `u = diskfun_poisson((th, r) -> -1 + 0*th, th -> 0*th, 100)`.

Method: spectral method in coefficient space, with the Fourier basis in the
periodic theta-direction and the ultraspherical spectral method in the
radial direction.  The matrix equation decouples into n linear systems
which, using parity properties, are tridiagonal + rank-1 and are solved with
the Sherman-Morrison formula (O(m n) complexity).  (A. Townsend, H. Wilber.)
"""
Base.@nospecializeinfer function diskfun_poisson(@nospecialize(f), @nospecialize(bc), m, n = m)
    # Call Helmholtz code with K = 0:
    return diskfun_helmholtz(f, 0, bc, m, n)
end

"""
    u = diskfun_helmholtz(f, K, bc, n)
    u = diskfun_helmholtz(f, K, bc, m, n)

Fast Helmholtz solver with Dirichlet boundary conditions for the disk (port
of the static method diskfun.helmholtz): solves laplacian(u) + K^2 u = f on
the unit disk, i.e. in polar coordinates

    r^2 u_rr + r u_r + u_{theta theta} + r^2 K^2 u = r.^2 * f,

discretized on an n x n (or m x n) grid (n must be even), with
u(theta, 1) = bc(theta).  `f` may be a function of (theta, r), a DISKFUN,
or a matrix of Fourier-Chebyshev coefficients.  The solution is returned as
a DISKFUN.  See `diskfun_poisson` for the method.
"""
Base.@nospecializeinfer function diskfun_helmholtz(@nospecialize(f), K, @nospecialize(bc), m, n = m)
    m = 2 * m + 1

    # Is n even?
    if mod(n, 2) == 1
        cheb_error("DISKFUN:HELMHOLTZ:N", "The Fourier discretization size must be even.")
    end

    # Construct operators
    D1 = ultraS_diffmat(m, 1)                 # 1st order ultraS diffmat
    D2 = ultraS_diffmat(m, 2)                 # 2nd order ultraS diffmat
    Mr = ultraS_multmat(m, [0; 1], 1)         # multiplication of r in ChebU
    Mr2 = ultraS_multmat(m, [0.5; 0; 0.5], 2) # multiplication of r^2 in ultra2
    Mr2c = ultraS_multmat(m, [0.5; 0; 0.5], 0) # multiplication of r^2 in Cheb
    S1 = ultraS_convertmat(m, 0, 1)           # convert chebT coeffs -> ultra2
    S12 = ultraS_convertmat(m, 1, 1)          # convert chebU coeffs -> ultra2

    # Discretization grid:
    x0 = chebpts(m)
    th0 = pi .* trigpts(n)

    # Forcing term:
    local F, realValued
    if f isa Function
        f0 = f
        fs = _diskfun_helmholtz_swap(f0)
        rhs_r, rhs_theta = _sa_meshgrid(x0, th0)
        F = rhs_r .^ 2 .* _sa_evalarrays(fs, rhs_r, rhs_theta)
        # If F is real-valued, we will use symmetry to reduce # computations
        realValued = isreal(F)
        F = transpose(S1 * vals2coeffs(ChebTech2, Matrix(transpose(F))))   # Get (C^{(2)},trigvals) basis
        F = vals2coeffs(TrigTech, Matrix(F))
    elseif f isa DiskFun
        realValued = true # for now assume diskfuns are real
        F = coeffs2(f, n, m)
        F = S1 * Mr2c * F # r.^2*rhs in C^{2}
        F = transpose(F)
    elseif f isa AbstractArray{<:Number} || f isa Number # assume these are chebyshev coeffs
        # add check if real-valued; for now we will just assume not.
        realValued = false
        f = alias(ChebTech2, _diskfun_tomat(transpose(alias(TrigTech, _diskfun_tomat(transpose(_diskfun_tomat(f))), n))), m) # get correct size
        F = S1 * Mr2c * f # r.^2*rhs in C^{2}
        F = transpose(F)
    end
    F = Matrix(F)

    # If F is real-valued, we will use symmetry to reduce # computations
    # How many Fourier coeffs we need to solve for? n if rv=0, n/2 +1 if rv=1
    d = div(n, 2) * (realValued ? -1 : 0) + n + (realValued ? 1 : 0)

    # Set up LHS
    L = Mr2 * D2 + S12 * Mr * D1 + K^2 * S1 * Mr2c
    L = L[1:end-2, :] # Eliminate last two rows to make room for BCs.

    # Boundary conditions
    bcvals = _diskfun_fevalbc(bc, th0)
    bc = vec(vals2coeffs(TrigTech, bcvals))
    S1 = S1[1:end-2, :] # Make S1 the right size for including BCs.

    # Set up for Sherman-Morrison solve
    W = vcat(1.0, zeros(div(m - 1, 2)))

    CFS = zeros(ComplexF64, m, n)
    # Main loop
    for k in 1:d
        j = -div(n, 2) + k - 1 # Wave number
        a = mod(j, 2) + 1 # Even a=1 or odd a=2 wave number
        B = L - j^2 * S1

        # We will keep the odd or even contributions only;
        kB = [spzeros(1, div(m - 1, 2) + abs(mod(j, 2) - 1)); B[a:2:end, a:2:end]]
        kB[1, 1] = 1

        # Correct size of vectors (different size system depending on wave
        # number)
        w = W[1:end-(a-1)]

        # Set up RHS
        b = vcat(bc[k], F[k, a:2:end-2])

        # We solve Ax=b by Sherman Morrison formula:
        # inv(A)b = inv(B + wv^t)b = inv(B)b - ( inv(B)wv^t * inv(B)b)/(1+v^t*inv(B)w)
        invBb = kB \ b
        invBw = kB \ w

        # We want to compute
        # CFS(a:2:end, k) = invBb-(invBw*v*invBb)/(1+v*invBw);
        # But this can be made faster by using the fact that v=[0 1 1 1 ... 1]:
        CFS[a:2:end, k] = invBb .- msum(invBb[2:end]) .* invBw ./ (1 + msum(invBw[2:end]))
    end

    # When F is real-valued, this gets the rest of the Fourier coeffs
    if realValued
        CFS[:, d+1:n] = reverse(conj(CFS[:, 2:d-1]), dims = 2)
    end

    # Solution returned as a diskfun:
    return diskfun_coeffs2diskfun(CFS)
end

# Switch the callback convention while keeping a concrete capture for sampling.
_diskfun_helmholtz_swap(f::F) where {F} = (r, th) -> f(th, r)

# MATLAB feval(bc, th) of the boundary data: a function of theta (evaluated
# pointwise), a CHEBFUN or a number.
_diskfun_fevalbc(bc::ChebFun, th) = _diskfun_tomat(feval(bc, th))
_diskfun_fevalbc(bc::Number, th) = fill(float(bc), length(th), 1)
_diskfun_fevalbc(bc::VecOp, th) = _diskfun_tomat(bc.f(th))
_diskfun_fevalbc(@nospecialize(bc), th) = _diskfun_tomat(_sa_tonummat(map(bc, th)))

"""
    Y = diskfun_harmonic(L, m)
    Y = diskfun_harmonic(L, m, "dirichlet")
    Y = diskfun_harmonic(L, m, "neumann")

Normalized, real-valued eigenfunction of the Laplacian on the disk (port of
the static method diskfun.harmonic): `V_L^m(theta, r)` for homogeneous
Dirichlet (default) or Neumann boundary conditions.  For L >= 0 (Dirichlet)
V = A cos(L theta) J_L(a_m r), where J_L is the L-th Bessel function, a_m
its m-th positive zero and A a normalization factor; for L < 0,
V = A sin(|L| theta) J_|L|(a_m r).  The harmonics form an orthogonal basis
with respect to the polar measure.
"""
function diskfun_harmonic(L, m, type = nothing)
    if type === nothing || (type isa AbstractArray && isempty(type))
        type = "dirichlet"
    end

    Lsign = sign(L + 1)
    L = abs(L)

    if lowercase(String(type)) == "dirichlet"
        # Calculate the mth positive zero of the Lth Bessel function
        # We would like to do the following (which is much faster). However,
        # that algorithm is not particularly accurate.
        #  Jzero = besselroots(L, m);
        #  Jzero = Jzero( m );

        # Instead, we currently use chebfun/roots:
        Jzero = roots(chebfun(x -> besselj(L, x), [sqrt((3 / 4)^2 * pi^2 + L^2), (m + L / 2) * pi]))
        Jzero = Jzero[m]

        # Compute the normalization
        nrmlz = sqrt(2) / (sqrt((1 + Float64(L == 0)) * pi) * abs(besselj(L + 1, Jzero)))

        # Create a diskfun object for cylindrical harmonic:
        if abs(max(0, Lsign)) == 1
            # Use cosine(L*theta) basis
            return diskfun((theta, r) -> cos(L * theta) * besselj(L, r * Jzero) * nrmlz, "polar")
        else
            # Use sin(L*theta) basis
            return diskfun((theta, r) -> sin(L * theta) * besselj(L, r * Jzero) * nrmlz, "polar")
        end
    elseif lowercase(String(type)) == "neumann"
        if L == 0 && m == 1
            # Case where eigenvalue is zero; constant mode
            return diskfun(1)
        else
            # The x-term is not present when L=0
            Jzero = roots(chebfun(x -> L * besselj(L, x) - mpower(x, min(1, L)) * besselj(L + 1, x),
                                  [L, (m + L / 2) * pi]))
            Jzero = Jzero[m] # When L=0 this is still the correct index

            # Compute the normalization
            nrmlz = sqrt(2) / (sqrt((1 - L^2 / Jzero^2) * (1 + Float64(L == 0)) * pi) *
                               abs(besselj(L, Jzero)))

            # Create a diskfun object for the harmonic:
            if abs(max(0, Lsign)) == 1
                # Use cosine(L*theta) basis
                return diskfun((theta, r) -> cos(L * theta) * besselj(L, r * Jzero) * nrmlz, "polar")
            else
                # Use sin(L*theta) basis
                return diskfun((theta, r) -> sin(L * theta) * besselj(L, r * Jzero) * nrmlz, "polar")
            end
        end
    else
        cheb_error("CHEBFUN:DISKFUN:HARMONIC:TYPE",
                   "Unrecognized harmonic type." *
                   " Only dirichlet and neumann are available types.")
    end
end
