# Ports of @spinop*/discretize.m and @spinoperator/computeLR.m.
# Copyright 2017 The University of Oxford and The Chebfun Developers.

"""
    L, Nc = discretize(S::SpinOp, N)

Use a Fourier spectral method in coefficient space to discretize `S` at
`N` grid points. `L` is the vector of diagonal entries of the linear
operator. `Nc` represents the differential part of the nonlinearity.
"""
function discretize(S::SpinOp, N)
    dom = S.domain
    nVars = S.numVars
    funcNc = S.nonlinearPartCoeffs
    pref = cheboppref()
    pref.discretization = trigspec

    L = _spinop_discretize1(S.lin, nVars, dom, Int(N), pref)
    Nc = funcNc isa Number ? funcNc : _spinop_discretize1(funcNc, nVars, dom, Int(N), pref)
    return L, Nc
end

Base.@nospecializeinfer function _spinop_discretize1(@nospecialize(op), nVars, dom, N, pref)
    # Add the independent variable for CHEBOP's system convention.
    op = op isa VecOp ? op.f : op
    func = _chebop_withnargs(nVars+1, (x, u...) -> op(u...))
    mat = matrix(linop(chebop(func, dom)), N, pref)
    shift = iseven(N) ? fftshift : ifftshift
    diagBlocks = [shift(collect(diag(mat[(k-1)*N+1:k*N, (k-1)*N+1:k*N]))) for k in 1:nVars]
    L = vcat(diagBlocks...)
    return isreal(L) ? real.(L) : L
end

# MATLAB substitutes 1 for each unknown and 1 or 0 for each Laplacian power
# to find its constant coefficients. Dispatch performs the same substitution
# in Julia without rewriting closures or losing their captured values.
function _spinop_harmonic(probe::_SpinOpHarmonicProbe, order)
    push!(probe.used, order)
    return _spinop_withvalue(probe, Float64(probe.active[order]) * probe.value)
end

laplacian(probe::_SpinOpHarmonicProbe) = _spinop_harmonic(probe, 1)
lap(probe::_SpinOpHarmonicProbe) = laplacian(probe)
biharmonic(probe::_SpinOpHarmonicProbe) = _spinop_harmonic(probe, 2)
biharm(probe::_SpinOpHarmonicProbe) = biharmonic(probe)
triharmonic(probe::_SpinOpHarmonicProbe) = _spinop_harmonic(probe, 3)
triharm(probe::_SpinOpHarmonicProbe) = triharmonic(probe)
quadharmonic(probe::_SpinOpHarmonicProbe) = _spinop_harmonic(probe, 4)
quadharm(probe::_SpinOpHarmonicProbe) = quadharmonic(probe)
quintharmonic(probe::_SpinOpHarmonicProbe) = _spinop_harmonic(probe, 5)
quintharm(probe::_SpinOpHarmonicProbe) = quintharmonic(probe)

# Keep the substitution flags available when a harmonic takes an arithmetic
# expression such as lap(0.25*u) as its argument.
_spinop_withvalue(p::_SpinOpHarmonicProbe, value) = _SpinOpHarmonicProbe(p.active, p.used, value)
Base.broadcastable(p::_SpinOpHarmonicProbe) = Ref(p)
Base.:*(a::Number, p::_SpinOpHarmonicProbe) = _spinop_withvalue(p, a * p.value)
Base.:*(p::_SpinOpHarmonicProbe, a::Number) = _spinop_withvalue(p, p.value * a)
Base.:/(p::_SpinOpHarmonicProbe, a::Number) = _spinop_withvalue(p, p.value / a)
Base.:+(p::_SpinOpHarmonicProbe) = p
Base.:+(p::_SpinOpHarmonicProbe, q::_SpinOpHarmonicProbe) = _spinop_withvalue(p, p.value + q.value)
Base.:+(a::Number, p::_SpinOpHarmonicProbe) = _spinop_withvalue(p, a + p.value)
Base.:+(p::_SpinOpHarmonicProbe, a::Number) = _spinop_withvalue(p, p.value + a)
Base.:-(p::_SpinOpHarmonicProbe, q::_SpinOpHarmonicProbe) = _spinop_withvalue(p, p.value - q.value)
Base.:-(a::Number, p::_SpinOpHarmonicProbe) = _spinop_withvalue(p, a - p.value)
Base.:-(p::_SpinOpHarmonicProbe, a::Number) = _spinop_withvalue(p, p.value - a)
Base.:-(p::_SpinOpHarmonicProbe) = _spinop_withvalue(p, -p.value)

_spinop_coefficient(x) = x
_spinop_coefficient(p::_SpinOpHarmonicProbe) = p.value

Base.@nospecializeinfer function _spinop_harmonicCoeffs(@nospecialize(op), nVars, active, used)
    op = op isa VecOp ? op.f : op
    probe = _SpinOpHarmonicProbe(active, used, 1.0)
    value = op(ntuple(_ -> probe, nVars)...)
    terms = value isa Union{Number,_SpinOpHarmonicProbe} ? (value,) : value
    return _spinop_coefficient.(terms)
end

"""
    L, Nc = discretize(S::Union{SpinOp2,SpinOp3}, N)

Discretize the constant-coefficient differential operator `S` in Fourier
coefficient space with `N` grid points in each direction. `L` stores the
diagonal entries of the linear operator on a matrix in 2D or a tensor in
3D. The nonlinearity has no derivatives, so `Nc = 1`.
"""
function discretize(S::Union{SpinOp2,SpinOp3}, N)
    N = Int(N)
    dom = S.domain
    nVars = S.numVars
    dim = getDimension(S)

    # The Laplacian is a Kronecker sum of second-order differentiation
    # matrices. Form its diagonal directly, in the same order as the sum.
    D2 = real.(collect(diag(trigspec_diffmat(N, 2)))) * (2*pi/(dom[2]-dom[1]))^2
    D2 = iseven(N) ? fftshift(D2) : ifftshift(D2)
    lapmat = dim == 2 ? [D2[i] + D2[j] for i in 1:N, j in 1:N] :
        [D2[i] + D2[j] + D2[k] for i in 1:N, j in 1:N, k in 1:N]

    # MATLAB's substitutions for the fifth coefficient also retain the
    # fourth-order term.
    active = ((true, false, false, false, false),
              (false, true, false, false, false),
              (false, false, true, false, false),
              (false, false, false, true, false),
              (false, false, false, true, true))
    used = BitSet()
    A, B, C, D, E = map(flags -> _spinop_harmonicCoeffs(S.lin, nVars, flags, used), active)
    bihmat = 2 in used ? mpower(lapmat, 2) : 0
    trihmat = 3 in used ? mpower(lapmat, 3) : 0
    quadhmat = 4 in used ? mpower(lapmat, 4) : 0
    quinthmat = 5 in used ? mpower(lapmat, 5) : 0
    isempty(used) && fill!(lapmat, 0)

    # The original builds the Laplacian matrix whenever any power is used,
    # even when the operator itself has no first-order Laplacian term.
    L = vcat((A[k] .* lapmat .+ B[k] .* bihmat .+ C[k] .* trihmat .+
               D[k] .* quadhmat .+ E[k] .* quinthmat for k in 1:nVars)...)
    return isreal(L) ? real.(L) : L, 1
end

function _spinopsphere_sinSquared(m)
    P = sparse(1.0I, m+1, m)
    P[1, 1] = 0.5
    P[m+1, 1] = 0.5
    Q = sparse(1.0I, m+5, m+5)[3:m+2, :]
    Q[1, 3] = 1
    Q[1, m+3] = 1

    Msin2 = sparse(toeplitz([0.5; 0; -0.25; zeros(m+2)])[:, 3:m+3])
    Tsin2 = mround.(Q * Msin2 * P, 15)
    return Tsin2, P, Q
end

"""
    L, Nc = discretize(S::SpinOpSphere, N)

Discretize `S` using the double Fourier sphere method with `N` grid
points in each direction. The linear operator is a sparse matrix of
size `N^2 × N^2` per variable. The nonlinearity has no derivatives,
so `Nc = 1`.
"""
function discretize(S::SpinOpSphere, N)
    N = Int(N)
    nVars = S.numVars
    m = n = N
    modes = collect(-m/2:m/2-1)
    Dm = spdiagm(im .* [0.0; modes[2:end]])
    D2m = spdiagm(-modes.^2)
    D2n = spdiagm(-collect(-n/2:n/2-1).^2)
    Im, In = sparse(1.0I, m, m), sparse(1.0I, n, n)

    Tsin2, P, Q = _spinopsphere_sinSquared(m)
    row = [0; 0; im/4; zeros(m+2)]
    Mcossin = sparse(toeplitz(conj.(row), row)[:, 3:m+3])
    Tcossin = map(z -> complex(mround(real(z), 15), mround(imag(z), 15)), Q * Mcossin * P)
    lapmat = kron(In, Tsin2 * D2m + real.(Tcossin * Dm)) + kron(D2n, Im)

    A = _spinop_harmonicCoeffs(S.lin, nVars, (true, false, false, false, false), BitSet())
    L = _blkdiag((A[k] * lapmat for k in 1:nVars)...)
    return L, 1
end

"""
    computeLR(S, dt, L, M)

Return `M` contour points around each eigenvalue of the time-scaled linear
operator `dt * L`. For real eigenvalues, use the upper half-circle.
"""
function computeLR(::SpinOperator, dt, L, M)
    theta = collect(1:M) .- 0.5
    factor = isreal(L) ? im*pi : 2im*pi
    r = mexp.((factor .* theta) ./ M)
    return dt .* vec(L) .+ rowmat(r)
end
