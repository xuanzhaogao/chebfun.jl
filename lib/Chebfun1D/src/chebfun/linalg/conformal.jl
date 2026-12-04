# Ports of the top-level conformal.m and conformal2.m (numerical conformal
# maps represented by rational functions).
#
# The 'plots' option of the MATLAB codes is accepted but ignored (plotting
# lives in the plotting component).

"""
    f, finv, pol, polinv = conformal(C, ctr = 0, options...)

Conformal map to the unit disk (port of conformal.m).  Computes a conformal
map `f` of the region bounded by the complex periodic CHEBFUN `C` to the unit
disk and its inverse `finv`, with `f(ctr) = 0` and `f'(ctr) > 0`.  Both maps
are represented by functions evaluating rational functions (AAA
approximants); `pol` and `polinv` are the poles of `f` and `finv`.  (Use
`f, finv = conformal(C)` for the maps only.)

Options:
* `"tol", tol`: tolerance (default 1e-5).
* `"plots"`: (MATLAB: plots of the map and its inverse; ignored here.)
* `"numbers"`: prints various quantities.
* `"poly"`: uses a less robust algorithm based on polynomials instead of the
  Kerzman-Stein integral equation.

This experimental code is good for smooth simple regions, but easy to break.

Default algorithm:
  (1) Solve discretized Kerzman-Stein integral equation
  (2) Use AAA to approximate f and its inverse by rational functions
Alternative algorithm if "poly" is specified:
  (1) Use least-squares to find harmonic u s.t. u(z) = -log(abs(z-ctr)) on C
  (2) Set w = u+iv (v = harmonic conjugate of u)
  (3) Set f = z*exp(w(z-ctr));
  (4) Use AAA to approximate f and its inverse by rational functions

References:
A. Gopal and L. N. Trefethen, Representation of conformal maps by rational
functions, Numer. Math. 142 (2019), 359--382.
L. N. Trefethen, Numerical conformal mapping with rational functions, Comp.
Meth. Funct. Th. 20 (2020), 369-387.

See also `conformal2`.
"""
function conformal(C, varargin...)
    t1 = time()
    ctr, tol, plots, numbers, poly = _conformal_parseinputs(C, varargin...)
    err = Inf
    scl = norm(minus(C, ctr), Inf)
    local Z, W, M, n, A

    if poly == 0               # DEFAULT ALGORITHM: KERZMAN-STEIN INTEGRAL EQUATION

        M = 300
        while err > tol
            M = M + 300
            g, Z, W = _conformal_kerzstein(rdivide(minus(C, ctr), scl), M, 0)
            Z = Z .* scl .+ ctr
            gc = vec(trigcoeffs(g))
            err = norm(gc[[collect(1:10); collect(length(gc)-9:length(gc))]])  # a crude error measure
            if (err > tol) && (M >= 1200)
                cheb_warn("", "CONFORMAL did not converge")
                break
            end
        end

    else                       # ALTERNATIVE ALGORITHM: POLYNOMIAL EXPANSION

        logn = 4
        dom = domain(C)
        dom = dom[[1, end]]
        while err > tol
            n = Int(mround(2^logn))               # degree of polynomial
            M = 8 * n                             # number of sample points
            logn = logn + 1 / 2
            Z = _conformal_vec(feval(C, dom[1] .+ collect(1:M) .* (dom[2] - dom[1]) ./ M))  # sample points
            Zscl = (Z .- ctr) ./ scl              # rescale to improve conditioning
            G = -log.(abs.(Zscl))                 # RHS for Dirichlet problem
            n1 = 0:n                              # exponents for real part
            n2 = 1:n                              # of exponents for imag part
            Q = ones(ComplexF64, M, 1)            # Arnoldi.  Q has orthog cols of norm sqrt(M).
            H = zeros(n + 1, n)
            for k in 1:n
                v = Zscl .* Q[:, k]
                v = v .- Q * (Q' * v) ./ M        # or execute twice for better orthogonality!
                H[k+1, k] = norm(v) / sqrt(M)     # At end, Zscl.*Q(:,1:n)/M = Q*H
                Q = [Q v ./ H[k+1, k]]            # Q has orthog cols of norm sqrt(M)
            end
            A = [real.(Q) imag.(Q[:, 2:end])]
            c = A \ G                             # soln of least-squares problem
            err = norm(A * c .- G, Inf)           # max error
            cc = c[n1 .+ 1] .- im .* [0; c[n + 1 .+ n2]]  # coeffs for harmonic -> analytic
            W = Zscl .* exp.(Q * cc)              # images on boundary
            if (err > tol) && (logn >= 9.5)
                cheb_warn("", "CONFORMAL did not converge")
                break
            end
        end

    end

    w2 = warning_state("CHEBFUN:aaa:Froissart")
    warning_off("CHEBFUN:aaa:Froissart")
    local f0, pol, finv, polinv, f
    try
        f0, pol = aaa(W, Z, "tol", tol; nargout = 2)   # forward map
        zz = 1e-4 * scl .* [1, im, -1, -im]           # finite diff for simplicity
        dwdz = sum(f0(ctr .+ zz) ./ zz)               # derivative at ctr
        rot = exp(-im * angle(dwdz))                  # rotation for f'(ctr) > 0
        f = z -> rot .* f0(z)                         # rotate mapping function
        W = rot .* W                                  # rotate points on circle
        finv, polinv = aaa(Z, W, "tol", tol; nargout = 2)  # inverse map
    finally
        warning_set("CHEBFUN:aaa:Froissart", w2)
    end

    inC = _minpolygon(real.(pol), imag.(pol),      # check for poles of f in region
                      real.(Z), imag.(Z))
    if any(inC)
        cheb_warn("", "CONFORMAL: pole in region")
    end
    if !isempty(polinv) && minimum(abs.(polinv)) < 1  # check for poles of finv in disk
        cheb_warn("", "CONFORMAL: pole in disk")
    end
    tcomp = time() - t1

    # (Plots, if requested, are not produced in the Julia port.)

    # Print various quantities if requested
    if numbers
        println(" ")
        @printf("                         computation time in seconds:%6.2f\n", tcomp)
        @printf("            number of sample points Z on boundary, M:  %d\n", M)
        @printf("                      numbers of poles of f and finv:  %d, %d\n",
                length(pol), length(polinv))
        @printf("back-and-forth boundary error norm(Z-finv(f(Z)),inf):  %6.1e\n",
                norm(Z .- finv(f(Z)), Inf))
        @printf(" inverse back-and-forth error norm(W-f(finv(W)),inf):  %6.1e\n",
                norm(W .- f(finv(W)), Inf))
        @printf(" interior inverse error norm(.9*W-f(finv(.9*W)),inf):  %6.1e\n",
                norm(0.9 .* W .- f(finv(0.9 .* W)), Inf))
        if mtrue(poly)
            @printf("             max error of least-squares problem, err:  %6.1e\n", err)
            @printf("                                polynomial degree, n:  %d\n", n)
            @printf("                number of real degrees of freedom, N:  %d\n", 2 * n + 1)
            @printf("          condition number of least-squares matrix A:  %6.1e\n", cond(A))
        else
            @printf("                            rough error measure, err:  %6.1e\n", err)
        end
        println(" ")
    end

    return f, finv, pol, polinv
end

_conformal_vec(x::Number) = [x]
_conformal_vec(x::AbstractArray) = vec(x)

function _conformal_parseinputs(C, varargin...)
    ctr = 0                         # defaults
    tol = 1e-5
    plots = false
    numbers = false
    poly = 0
    j = 1
    nargin = length(varargin) + 1
    while j < nargin
        j = j + 1
        v = varargin[j-1]
        if v isa Number
            ctr = v
        elseif v isa Union{AbstractString,Symbol} && String(v) == "tol"
            j = j + 1
            tol = varargin[j-1]
        elseif v isa Union{AbstractString,Symbol} && String(v) == "plots"
            plots = true
        elseif v isa Union{AbstractString,Symbol} && String(v) == "numbers"
            numbers = true
        elseif v isa Union{AbstractString,Symbol} && String(v) == "poly"
            poly = 1
        end
    end
    winding_number = sum(mrdivide(diff(C), minus(C, ctr))) / (2im * pi)
    if abs(winding_number - 1) > tol
        cheb_error("CONFORMAL:parseinputs", "C must wind once counterclockwise around ctr")
    end
    return ctr, tol, plots, numbers, poly
end

# Given a smooth periodic chebfun C defining the boundary of a region Omega in
# the counterclockwise direction, this function computes the boundary
# correspondence function g for a conformal mapping from Omega to the unit
# disk, mapping ctr to 0.  It first finds M points (Z) on C that are equally
# spaced in arclength.  It then solves an integral equation to determine the
# images of these points (W) on the unit circle.  Finally, a periodic chebfun
# g is defined to map the arclengths associated with Z to their images on the
# unit circle.  The original version of this code comes from Anne Greenbaum
# and Trevor Caldwell.
# Reference:  Kerzman and Trummer, "Numerical conformal mapping via the Szego
# kernel," Journal of Computational and Applied Mathematics 14 (1986),
# 111-123.
function _conformal_kerzstein(C, M, ctr)
    # Express C as a function of arclength and compute its derivative

    S = arcLength(C)
    s = cumsum(abs(diff(C)))
    dC_arg = angle(diff(C))
    dC_arg = unwrap(minus(dC_arg, feval(dC_arg, 0)))
    u = inv(s)
    C = newDomain(C, vec(_linalg_mat(minandmax(u)[1])))
    D = feval(C, u)
    Dprime = diff(D)

    #  Set up and solve the integral equation

    ds = S / M
    svec = collect(0:M-1) .* ds
    Dvec = _conformal_vec(feval(D, svec))
    Z = Dvec
    Dprimevec = _conformal_vec(feval(Dprime, svec))
    gamdotvec = Dprimevec ./ abs.(Dprimevec)   # unit tangents
    d = 1 / (2im * pi)
    gvec = d .* conj.(gamdotvec ./ (ctr .- Dvec))
    A = Matrix{ComplexF64}(I, M, M)
    for j in 1:M
        w = Dvec[j]
        for i in 1:M
            z = Dvec[i]
            if i != j
                A[i, j] = A[i, j] - d * (conj(gamdotvec[i] / (z - w)) + gamdotvec[j] / (w - z)) * ds
            end
        end
    end
    fvec = A \ gvec

    #  Compute boundary correspondence function g

    Rprimevec = fvec .^ 2
    Rvec = -im .* gamdotvec .* (Rprimevec ./ abs.(Rprimevec))
    W = Rvec
    g = chebfun(Rvec, [0, S], "trig")

    return g, Z, W
end

"""
    f, finv, rho, pol, polinv = conformal2(C1, C2, options...)

Doubly-connected conformal map to an annulus (port of conformal2.m).
Computes a conformal map `f` of the smooth annular region bounded by the two
complex periodic CHEBFUNs `C1` (outer boundary) and `C2` (inner boundary,
enclosing the origin) to a circular annulus and its inverse `finv`.  Both maps
are represented by functions evaluating rational functions.  The circular
annulus has radii 1 and `rho < 1`, the conformal modulus, which is determined
as part of the calculation.  `pol` and `polinv` are the poles of `f` and
`finv`.

Options:
* `"tol", tol`: tolerance (default 1e-6).
* `"plots"`: (MATLAB: plots of the map and its inverse; ignored here.)
* `"numbers"`: prints various quantities.

This experimental code is only good for very simple regions.  Easy to break.

Algorithm:
  (1) Use least-squares to find constant rho < 1 and harmonic u s.t.
      u(z) = -log(abs(z)) on C1 and  u(z) = -log(abs(z)) + log(rho) on C2
  (2) Set f = z*exp(u(z)+iv(z));
  (3) Use AAA to approximate f and its inverse by rational functions

See also `conformal`.
"""
function conformal2(C1, C2, varargin...)
    t1 = time()
    tol, plots, numbers, poly = _conformal2_parseinputs(C1, C2, varargin...)
    err = Inf

    logn = 4
    dom1 = domain(C1); dom1 = dom1[[1, end]]    # endpoints of parameter range
    dom2 = domain(C2); dom2 = dom2[[1, end]]
    errvec = Float64[]
    local Z, W, M, n, rho
    while err > tol
        n = Int(mround(2^logn))                 # degree of polynomial
        M = 8 * n                               # # of sample points on each curve
        MM = collect(1:M)
        Z1 = _conformal_vec(feval(C1, dom1[1] .+ MM .* (dom1[2] - dom1[1]) ./ M))  # sample points, outer curve
        Z2 = _conformal_vec(feval(C2, dom2[1] .+ MM .* (dom2[2] - dom2[1]) ./ M))  # sample points, inner curve
        Z = [Z1; Z2]
        H = -log.(abs.(Z))                      # RHS for Dirichlet problem
        H[M .+ MM] = H[M .+ MM] .+ 1
        rvec = [zeros(M); ones(M)]
        Hes, P = VAorthog(Z, n)                 # orthogonalize nonnegative powers
        Hes2, P2 = VAorthog(Z .^ (-1), n)       # orthogonalize negative powers
        A = [real.(P) real.(P2) -imag.(P) -imag.(P2) rvec]
        N = size(A, 2)
        c = A \ H                               # soln of least-squares problem
        logrho = 1 - c[end]
        rho = exp(logrho)                       # conformal modulus
        err = norm(A * c .- H, Inf)             # max error
        push!(errvec, err)
        c = c[1:end-1]
        c = reshape(c, :, 2) * [1, im]
        F = [P P2] * c
        W = Z .* (exp.(F))
        logn = logn + 1 / 2
        if (err > tol) && (logn > 8)
            cheb_warn("", "CONFORMAL2 did not converge")
            break
        end
    end

    w2 = warning_state("CHEBFUN:aaa:Froissart")
    warning_off("CHEBFUN:aaa:Froissart")
    local f, pol, finv, polinv
    try
        f, pol = aaa(W, Z, "tol", tol; nargout = 2)          # forward map
        finv, polinv = aaa(Z, W, "tol", tol; nargout = 2)    # inverse map
    finally
        warning_set("CHEBFUN:aaa:Froissart", w2)
    end
    tcomp = time() - t1

    # (Plots, if requested, are not produced in the Julia port.)

    # Print various quantities if requested
    if numbers
        println(" ")
        @printf("                 computation time in seconds:%6.2f\n", tcomp)
        @printf("umber of sample points Z on each boundary, M:  %d\n", M)
        @printf("              numbers of poles of f and finv:  %d, %d\n",
                length(pol), length(polinv))
        @printf("       boundary error norm(Z-finv(f(Z)),inf):  %6.1e\n",
                norm(Z .- finv(f(Z)), Inf))
        @printf("        inverse error norm(W-f(finv(W)),inf):  %6.1e\n",
                norm(W .- f(finv(W)), Inf))
        @printf("                 interior inverse error norm:  %6.1e\n",
                norm(sqrt(rho) .* W[1:M] .- f(finv(sqrt(rho) .* W[1:M])), Inf))
        @printf("     max error of least-squares problem, err:  %6.1e\n", err)
        @printf("                        polynomial degree, n:  %d\n", n)
        @printf("        number of real degrees of freedom, N:  %d\n", 2 * n + 1)
        println(" ")
    end

    return f, finv, rho, pol, polinv
end

function _conformal2_parseinputs(C1, C2, varargin...)
    tol = 1e-6
    plots = false
    numbers = false
    poly = false
    j = 2
    nargin = length(varargin) + 2
    while j < nargin
        j = j + 1
        v = varargin[j-2]
        if v isa Union{AbstractString,Symbol} && String(v) == "tol"
            j = j + 1
            tol = varargin[j-2]
        elseif v isa Union{AbstractString,Symbol} && String(v) == "plots"
            plots = true
        elseif v isa Union{AbstractString,Symbol} && String(v) == "numbers"
            numbers = true
        elseif v isa Union{AbstractString,Symbol} && String(v) == "poly"
            poly = true
        end
    end
    return tol, plots, numbers, poly
end
