# Port of aaa.m: AAA and AAA-Lawson (near-minimax) real or complex rational
# approximation.

# MATLAB `isfloat(x)` for the numeric inputs of the approximation codes (Julia
# callers may pass integer arrays where MATLAB would have doubles).
_approx_isfloat(x) = (x isa Number && !(x isa Bool)) ||
    (x isa AbstractArray{<:Number} && !(eltype(x) <: Bool))

# MATLAB `F(Z)` for a function handle or chebfun F and a vector (or array) Z.
# Julia functions are evaluated pointwise; VecOps and chebfuns on the array.
function _approx_evalF(F, Z)
    if F isa ChebFun
        return feval(F, Z)
    elseif F isa VecOp
        return Z isa Number ? F.f([Z])[1] : F.f(Z)
    elseif Z isa Number
        return F(Z)
    else
        return map(F, Z)
    end
end

_approx_parseF(F) = F
function _approx_parseF(F::AbstractString)
    op = chebfun_str2op(F)
    return op isa Number ? (x -> op) : op
end

# Float version of a numeric array (pitfall 24).
_approx_float(x::AbstractArray{<:Real}) = Array{Float64}(x)
_approx_float(x::AbstractArray{<:Complex}) = Array{ComplexF64}(x)
_approx_float(x::AbstractArray) = Array{promote_type(map(typeof, x)..., Float64)}(x)
_approx_float(x::Number) = float(x)

# MATLAB `[Z, uni] = unique(Z, 'stable')`: first occurrences, in order
# (-0.0 == 0.0 as in MATLAB).
function _approx_uniquestable(Z::AbstractVector)
    seen = Dict{eltype(Z),Int}()
    uni = Int[]
    for (i, z) in pairs(Z)
        key = z + zero(z)
        if !haskey(seen, key)
            seen[key] = i
            push!(uni, i)
        end
    end
    return Z[uni], uni
end

"""
    r = aaa(F, Z, options...)
    r, pol, res, zer, zj, fj, wj, errvec, wt = aaa(F, Z, options...; nargout=9)

Port of aaa.m: AAA and AAA-Lawson (near-minimax) real or complex rational
approximation.  `r = aaa(F, Z)` computes the AAA rational approximant `r` (a
function of a number or an array) to data `F` on the set of sample points `Z`.
`F` may be given by its values at `Z`, or as a chebfun, a function, or a
simple expression string such as `"abs(x)"`. Functions and expressions
are evaluated pointwise. `aaa(F, Z, "degree", N)` attempts to compute the minimax
approximation of degree N (i.e., rational type (N, N)).  If `"deriv_deg", k`
is specified, `r` is a Vector of k+1 functions: the rational approximant and
its first k derivatives.

With `nargout > 1` all outputs are returned as a tuple:
`pol, res, zer` are the poles, residues and zeros of `r`; `zj, fj, wj` the
support points, values `fj = r(zj)` and weights of the barycentric
representation; `errvec` the errors ||f-r||_infty in successive AAA steps
(degrees 0, 1, ...); `wt` the final Lawson weight vector.  The residues are
recomputed by least squares when `nargout > 2` (as in MATLAB).

Options (name, value pairs, MATLAB names):
- `"tol"`, TOL: relative tolerance (default 1e-13),
- `"degree"`, N: maximal degree (default 99); like `"mmax"`, N+1, except that
  Lawson is turned on by default,
- `"mmax"`, MMAX: maximal number of terms in the barycentric representation
  (default 100),
- `"dom"`, DOM: domain (default [-1, 1]); no effect if Z is provided,
- `"cleanup"`, `"off"` or 0: no removal of Froissart doublets (2: alternative
  cleanup),
- `"cleanuptol"`, CLEANUPTOL: cleanup tolerance (default TOL),
- `"lawson"`, NLAWSON: number of Lawson steps (Inf: adaptive),
- `"damping"`, DAMPRATIO: Lawson damping ratio (default 1),
- `"sign"`, `"on"` or 1: modification good for approximating sign functions,
- `"deriv_deg"`, k: maximal degree of returned derivatives (default 0).

If `"degree"` is specified and `"lawson"` is not, AAA-Lawson iteration is
used to approximate the minimax approximant.  `r = aaa(F)` without Z: if `F`
is a vector, `Z = linspace(-1, 1, length(F))`; if `F` is a function, AAA
attempts to resolve `F` on [-1, 1] (or `"dom"`).

References: Nakatsukasa, Sete & Trefethen, SIAM J. Sci. Comp. 40 (2018);
Nakatsukasa & Trefethen, SIAM J. Sci. Comp. 42 (2020).
"""
Base.@nospecializeinfer function aaa(@nospecialize(F), @nospecialize(varargin...); nargout::Int = 1)
    # Parse inputs:
    F, Z, M, dom, tol, mmax, cleanup_flag, cleanup_tol, needZ, mmax_flag,
        nlawson, dampratio, degree_flag, degree, sign_flag, deriv_deg =
        _aaa_parseInputs(_approx_parseF(F), varargin...)

    if needZ == 1
        # Z was not provided.  Try to resolve F on its domain.
        out = _aaa_autoZ(F, dom, tol, mmax, cleanup_flag, cleanup_tol, mmax_flag,
                         nlawson, dampratio, degree_flag, degree, sign_flag)
        nargout <= 1 && return out[1]
        return (out..., nothing)       # (wt is not assigned in this case)
    end

    return _aaa_fromSamples(F, Z, tol, mmax, cleanup_flag, cleanup_tol,
                            nlawson, dampratio, sign_flag, deriv_deg, nargout)
end

# Specialize the iteration on the samples. Callback types stay in _approx_evalF.
function _aaa_fromSamples(F, Z, tol, mmax, cleanup_flag, cleanup_tol,
                          nlawson, dampratio, sign_flag, deriv_deg, nargout)
    # Remove infinite or NaN function values and repeated entries:
    toKeep = .!isinf.(F) .& .!isnan.(F)
    F = F[toKeep]
    Z = Z[toKeep]
    Z, uni = _approx_uniquestable(Z)
    F = F[uni]

    # Initialization for AAA iteration:
    M = length(Z)
    abstol = tol * norm(F, Inf)               # Absolute tolerance
    J = collect(1:M)
    TC = typeof(mrecip(zero(eltype(Z))))
    TA = promote_type(TC, eltype(F))
    zj = eltype(Z)[]
    fj = eltype(F)[]
    C = zeros(TC, M, 0)
    A = zeros(TA, M, 0)
    errvec = Float64[]
    R = fill(mean(F), M)
    doscale = 0                               # don't do diagonal scale until needed
    local wj, maxerr

    # AAA iteration:
    for m in 1:mmax
        # Introduce next support point:
        _, jj = mfindmax(abs.(F[J] .- R[J]))  # Select next support point
        push!(zj, Z[J[jj]])                   # Update support points
        push!(fj, F[J[jj]])                   # Update data values
        C = hcat(C, mrecip.(Z .- Z[J[jj]]))   # Next column of Cauchy matrix
        deleteat!(J, jj)                      # Update index vector
        A = hcat(A, (F .- fj[end]) .* C[:, end])   # Update Loewner matrix

        # Compute weights:
        if length(J) >= m                     # The usual tall-skinny case
            if doscale == 0
                _, s, V = msvd0(A[J, :])      # Reduced SVD
                if s[1] / s[end] > 1 / (3 * eps())
                    doscale = 1
                else                          # The usual, not too ill-cond case
                    wj = _aaa_weights(s, V, sign_flag)
                end
            end
            if doscale == 1   # ill-cond; diag scaling to improve conditioning (due to Fei Xue)
                AJ = A[J, :]
                colvecA = [norm(view(AJ, :, k)) for k in axes(AJ, 2)]
                _, s, V = msvd0(AJ ./ transpose(colvecA))
                wj = _aaa_weights(s, V, sign_flag)
                wj = wj ./ colvecA            # transform back diag scaling
                wj = wj / norm(wj)
            end
        elseif length(J) >= 1
            V = mnull(A[J, :])                # Fewer rows than columns
            nm = size(V, 2)
            wj = V * ones(nm) / sqrt(nm)      # Aim for non-sparse wt vector
        else
            wj = ones(m) / sqrt(m)            # No rows at all (needed for Octave)
        end

        # Compute rational approximant:
        i0 = findall(!=(0), wj)               # Omit columns with wj = 0
        N = _aaa_matvec(C[:, i0], wj[i0] .* fj[i0])   # Numerator
        D = _aaa_matvec(C[:, i0], wj[i0])             # Denominator
        R = N ./ D
        Dinf = isinf.(D)
        R = Vector{promote_type(eltype(R), eltype(F))}(R)
        R[Dinf] = F[Dinf]                     # Interpolate at supp pts with wj~=0

        # Check if converged:
        maxerr = norm(F - R, Inf)
        push!(errvec, maxerr)
        if maxerr <= abstol
            break
        end
    end
    maxerrAAA = maxerr                        # Error at end of AAA

    # Lawson iteration (barycentric IRLS) if 'lawson' is specified with
    # NLAWSON > 0 or 'degree' is specified and 'lawson' is not (adaptive).
    wj0 = wj
    fj0 = fj                                  # Save params in case Lawson fails
    wt = fill(NaN, M)
    wt_new = ones(M)
    if nlawson > 0                            # Lawson iteration
        maxerrold = maxerrAAA
        maxerr = maxerrold
        nj = length(zj)
        A = zeros(promote_type(TC, eltype(F)), M, 2 * nj)
        for j in 1:nj                         # Cauchy/Loewner matrix
            A[:, 2j-1] = mrecip.(Z .- zj[j])
            A[:, 2j] = F ./ (Z .- zj[j])
        end
        for j in 1:nj
            i = findall(==(zj[j]), Z)         # support pt rows are special
            A[i, :] .= 0
            A[i, 2j-1] .= 1
            A[i, 2j] = F[i]
        end
        stepno = 0
        local c
        while ((nlawson < Inf) && (stepno < nlawson)) ||
              ((nlawson == Inf) && (stepno < 20)) ||
              ((nlawson == Inf) && (maxerr / maxerrold < 0.999) && (stepno < 1000))
            stepno += 1
            wt = wt_new
            _, ss, V = msvd0(sqrt.(wt) .* A)
            c = V[:, end]
            if (sign_flag == 1) && (minimum(ss) > 0)
                c = V * (1 ./ ss .^ 2)
                c = c / norm(c)                # the 'sign' improvement
            end
            denom = zeros(M)
            num = zeros(M)
            for j in 1:nj
                denom = denom .+ c[2j] ./ (Z .- zj[j])
                num = num .- c[2j-1] ./ (Z .- zj[j])
            end
            R = num ./ denom
            for j in 1:nj
                i = findall(==(zj[j]), Z)     # support pt rows are special
                R[i] .= -c[2j-1] / c[2j]
            end
            err = F - R
            abserr = abs.(err)
            maxerrold = maxerr
            maxerr = mmaximum(abserr)
            relerr = abserr / maxerr
            wt_new = wt .* ((1 - dampratio) .+ dampratio .* relerr)
            wt_new = wt_new / norm(wt_new, Inf)
        end
        wj = c[2:2:end]
        fj = -c[1:2:end] ./ wj
        # If Lawson has not reduced the error, return to pre-Lawson values.
        if (maxerr > maxerrAAA) && (nlawson == Inf)
            wj = wj0
            fj = fj0
        end
    end

    # Remove support points with zero weight:
    I0 = findall(==(0), wj)
    zj = deleteat!(copy(zj), I0)
    wj = deleteat!(copy(wj), I0)
    fj = deleteat!(copy(fj), I0)

    # Construct function handle and compute poles, residues and zeros:
    r = _aaa_rhandle(zj, fj, wj)
    pol, res, zer = _aaa_prz(zj, fj, wj)

    if cleanup_flag == 1 && nlawson == 0      # Remove Froissart doublets
        r, pol, res, zer, zj, fj, wj =
            _aaa_cleanup(r, pol, res, zer, zj, fj, wj, Z, F, cleanup_tol)
    elseif cleanup_flag == 2 && nlawson == 0  # Alternative cleanup (undocumented)
        zj, fj, wj = _aaa_cleanup2(zj, fj, wj, Z, F, max(cleanup_tol, eps()))
        r = _aaa_rhandle(zj, fj, wj)
        pol, res, zer = _aaa_prz(zj, fj, wj)
    end

    # Compute derivatives, if requested by the user
    if deriv_deg >= 1
        r_output = Vector{Any}(undef, deriv_deg + 1)
        r_output[1] = r
        for k in 1:deriv_deg
            r_output[k+1] = x -> _aaa_diffbary(x, zj, fj, wj, k)
        end
        r = r_output
    end

    # Compute more accurate residues, if nargout > 2:
    if nargout > 2 && !isempty(pol)
        deg = max(0, length(zer) - length(pol))
        Aq = hcat(Z .^ transpose(collect(0:deg)), mrecip.(Z .- transpose(pol)))
        cq = Aq \ F
        res = cq[deg+2:end]
    end

    nargout <= 1 && return r
    return (r, pol, res, zer, zj, fj, wj, errvec, wt)
end

# Weight vector from the SVD (s, V) of the Loewner matrix.
function _aaa_weights(s, V, sign_flag)
    if sign_flag == 0
        smin = minimum(s)
        mm = findall(==(smin), s)             # Treat case of multiple min sing val
        nm = length(mm)
        return V[:, mm] * ones(nm) / sqrt(nm) # Aim for non-sparse wt vector
    else
        wj = V[:, end]
        if minimum(s) > 0
            wj = V * (1 ./ s .^ 2)            # the 'sign' improvement
            wj = wj / norm(wj)                # (see Trefethen memo Rat342, July 2024)
        end
        return wj
    end
end

_aaa_rhandle(zj, fj, wj) = zz -> reval(zz, zj, fj, wj)

# C*v for a Cauchy matrix C with infinite entries at the support points.
# Rows containing a non-finite entry are summed with plain (textbook) complex
# arithmetic, as MATLAB does (OpenBLAS zgemv turns (Inf+0i)*w into NaN+NaN*i,
# where MATLAB gets an infinite value, so that isinf(D) detects the support
# points); the other rows use BLAS.
function _aaa_matvec(C::AbstractMatrix, v::AbstractVector)
    y = C * v
    T = promote_type(eltype(C), eltype(v))
    for i in axes(C, 1)
        if any(x -> !isfinite(x), view(C, i, :))
            s = zero(T)
            for k in axes(C, 2)
                s += C[i, k] * v[k]
            end
            y[i] = s
        end
    end
    return y
end

# ---------------------------------------------------------------- PARSEINPUTS
Base.@nospecializeinfer function _aaa_parseInputs(@nospecialize(F), @nospecialize(varargin...))
    args = collect(Any, varargin)
    # Check if F is empty:
    if F === nothing || (F isa AbstractArray && isempty(F)) || (F isa ChebFun && isempty(F))
        cheb_error("AAA:emptyF", "No function given.")
    elseif F isa ChebFun
        if numColumns(F) != 1
            cheb_error("AAA:nColF", "Input chebfun must have one column.")
        end
    end

    # Sample points:
    Z = nothing
    if !isempty(args) && _approx_isfloat(args[1])
        # Z is given.
        Z = args[1]
        if isempty(Z)
            cheb_error("AAA:emptyZ", "If sample set is provided, it must be nonempty.")
        end
        popfirst!(args)
    end

    # Set defaults for other parameters:
    tol = 1e-13                    # Relative tolerance
    mmax = 100                     # Maximum number of terms
    degree = NaN                   # Specified degree
    cleanup_tol = 1e-13            # Cleanup tolerance
    nlawson = Inf                  # Number of Lawson steps (Inf means adaptive)
    dampratio = 1.0                # Lawson damping ratio (1 means normal)
    deriv_deg = 0                  # desired degree of the derivatives
    # Domain:
    dom = F isa ChebFun ? F.domain[[1, end]] : [-1.0, 1.0]
    cleanup_flag = 1               # Cleanup on
    mmax_flag = 0                  # Checks if mmax manually specified
    degree_flag = 0                # Checks if degree specified
    cleanup_set = 0                # Checks if cleanup_tol manually specified
    sign_flag = 0                  # Classic AAA without improvement for sign functions
    _isscalarfloat(v) = v isa Real && !(v isa Bool)
    while !isempty(args)           # Check if parameters have been provided
        key = args[1]
        val = length(args) >= 2 ? args[2] : nothing
        if mstrncmpi(key, "tol", 3)
            if _isscalarfloat(val)
                tol = float(val)
                if cleanup_set == 0 && tol > 0   # If not set, set cleanup_tol to tol
                    cleanup_tol = tol
                end
            end
        elseif mstrncmpi(key, "degree", 6)
            if _isscalarfloat(val)
                if (mmax_flag == 1) && (mmax != val + 1)
                    cheb_error("AAA:degmmaxmismatch", " mmax must equal degree+1.")
                end
                degree = val
                mmax = val + 1
                mmax_flag = 1
                degree_flag = 1
            end
        elseif mstrncmpi(key, "mmax", 4)
            if _isscalarfloat(val)
                if (mmax_flag == 1) && (mmax != val)
                    cheb_error("AAA:degmmaxmismatch", " mmax must equal degree+1.")
                end
                mmax = val
                mmax_flag = 1
            end
        elseif mstrncmpi(key, "lawson", 6)
            if _isscalarfloat(val)
                nlawson = val
            end
        elseif mstrncmpi(key, "damping", 6)
            dampratio = float(val)
        elseif mstrncmpi(key, "dom", 3)
            if val isa AbstractVector{<:Real} && length(val) == 2
                dom = Float64.(collect(val))
            end
            if F isa ChebFun
                if dom != F.domain[[1, end]]
                    cheb_warn("AAA:dom", "Given domain does not match that of the chebfun.\nResults may be inaccurate.")
                end
            end
        elseif mstrncmpi(key, "cleanuptol", 10)
            if _isscalarfloat(val)
                cleanup_tol = float(val)
                cleanup_set = 1
            end
        elseif mstrncmpi(key, "cleanup", 7)
            if mstrncmpi(val, "off", 3) || (val isa Number && val == 0)
                cleanup_flag = 0
            elseif val isa Number && val == 2   # Alternative cleanup
                cleanup_flag = 2
            end
        elseif mstrncmpi(key, "sign", 4)
            if mstrncmpi(val, "on", 2) || (val isa Number && val == 1)
                sign_flag = 1
            end
        elseif mstrncmpi(key, "deriv_deg", 9)
            if val isa Real
                deriv_deg = Int(val)
            end
        else
            cheb_error("AAA:UnknownArg", "Argument unknown.")
        end
        popfirst!(args)
        isempty(args) || popfirst!(args)
    end
    mmax = mmax isa Real && isfinite(mmax) ? Int(mmax) : mmax

    # Deal with Z and F:
    if Z === nothing && _approx_isfloat(F)
        # F is given as data values, pick same number of sample points:
        Z = linspace(dom[1], dom[2], length(F))
    end

    if Z !== nothing
        # Z is given:
        needZ = 0
        # Work with column vector:
        Z = _approx_float(vec(Z isa Number ? [Z] : Z))
        M = length(Z)
        # Function values:
        if F isa ChebFun || F isa Function
            # Sample F on Z:
            F = _approx_float(vec(_approx_evalF(F, Z)))
        elseif _approx_isfloat(F)
            # Work with column vector and check that it has correct length.
            F = _approx_float(vec(F isa Number ? [F] : F))
            if length(F) != M
                cheb_error("AAA:lengthFZ", "Inputs F and Z must have the same length.")
            end
        else
            cheb_error("AAA:UnknownF", "Input for F not recognized.")
        end
    else
        # Z was not given.  Set flag that Z needs to be determined.
        needZ = 1
        Z = Float64[]
        M = 0
    end

    if degree_flag == 0 && nlawson == Inf
        nlawson = 0
    end

    return F, Z, M, dom, tol, mmax, cleanup_flag, cleanup_tol, needZ, mmax_flag,
        nlawson, dampratio, degree_flag, degree, sign_flag, deriv_deg
end

# -------------------------------------------------------------------- CLEANUP
# Remove spurious pole-zero pairs.
function _aaa_cleanup(r, pol, res, zer, z, f, w, Z, F, cleanup_tol)
    # Find negligible residues:
    if any(!=(0), F)
        geometric_mean_of_absF = exp(mean(log.(abs.(F[F.!=0]))))
    else
        geometric_mean_of_absF = 0.0
    end
    Zdistances = fill(NaN, length(pol))
    for j in eachindex(Zdistances)
        Zdistances[j] = minimum(abs.(pol[j] .- Z))
    end
    ii = findall(abs.(res) ./ Zdistances .< cleanup_tol * geometric_mean_of_absF)
    ni = length(ii)
    if ni == 0
        return r, pol, res, zer, z, f, w
    elseif ni == 1
        cheb_warn("AAA:Froissart", "1 Froissart doublet")
    else
        cheb_warn("AAA:Froissart", "$(ni) Froissart doublets")
    end

    # For each spurious pole find and remove closest support point:
    z = copy(z)
    f = copy(f)
    for j in 1:ni
        azp = abs.(z .- pol[ii[j]])
        jj = findfirst(==(minimum(azp)), azp)
        # Remove support point(s):
        deleteat!(z, jj)
        deleteat!(f, jj)
    end

    # Remove support points z from sample set:
    for jj in eachindex(z)
        keep = Z .!= z[jj]
        F = F[keep]
        Z = Z[keep]
    end
    m = length(z)

    # Build Loewner matrix:
    Cm = mrecip.(Z .- transpose(z))           # Cauchy matrix.
    A = F .* Cm .- Cm .* transpose(f)         # Loewner matrix SF*C - C*Sf.

    # Solve least-squares problem to obtain weights:
    _, _, V = msvd0(A)
    w = V[:, m]

    # Build function handle and compute poles, residues and zeros:
    r = _aaa_rhandle(z, f, w)
    pol, res, zer = _aaa_prz(z, f, w)
    return r, pol, res, zer, z, f, w
end

# ------------------------------------------------------------------- CLEANUP2
# Alternative cleanup procedure to remove spurious pole-zero pairs.  This
# considers pole-zero distances.  Stefano Costa, August 2022.
function _aaa_cleanup2(z, f, w, aZ, aF, cleanup_tol)
    pol, res, zer = _aaa_prz(z, f, w)
    z = copy(z)
    f = copy(f)
    niter = 0
    while true
        niter += 1
        Z = aZ
        F = aF
        ii = Int[]
        for jj in eachindex(pol)
            dz = isempty(zer) ? 1e100 : minimum(abs.(zer .- pol[jj]))
            dS = abs.(Z .- pol[jj])
            ds = minimum(dS)
            if any(!=(0), F)
                q = 4 * pi .* abs.(F) .* dS
                Q = mean(q)                   # Arithmetic mean
            else
                Q = 0.0
            end
            Rq = 8 * cleanup_tol * Q / (4 * pi)   # Equivalent residue value

            # Conditions to expunge poles
            if (ds == 0) || (dz == 0)
                push!(ii, jj)
            elseif isreal(Z) && (abs(imag(pol[jj])) < eps()) &&
                   (real(pol[jj]) >= minimum(real.(Z))) && (real(pol[jj]) <= maximum(real.(Z)))
                push!(ii, jj)
            elseif all(abs.(Z) .== 1) && (abs(abs(pol[jj]) - 1) < eps())
                push!(ii, jj)
            elseif (dz / ds < 1) && (dz < max(cleanup_tol^2, eps()))
                push!(ii, jj)
            elseif (dz / ds) < sqrt(cleanup_tol)
                if !any(!=(0), imag.(F)) && (abs(real(res[jj])) < Rq)
                    push!(ii, jj)
                elseif abs(res[jj]) < Rq
                    push!(ii, jj)
                end
            end
        end
        ii = munique(ii)

        ni = length(ii)
        if ni == 0
            break
        elseif ni == 1
            cheb_warn("AAA:Froissart", "1 Froissart doublet, niter = $(niter)")
        else
            cheb_warn("AAA:Froissart", "$(ni) Froissart doublets, niter = $(niter)")
        end

        # For each spurious pole find and remove closest support point:
        for j in 1:ni
            azp = abs.(z .- pol[ii[j]])
            jj = findfirst(==(minimum(azp)), azp)
            deleteat!(z, jj)
            deleteat!(f, jj)
        end

        # Remove support points z from sample set:
        for jj in eachindex(z)
            keep = Z .!= z[jj]
            F = F[keep]
            Z = Z[keep]
        end
        m = length(z)

        # Build Loewner matrix:
        Cm = mrecip.(Z .- transpose(z))       # Cauchy matrix.
        A = F .* Cm .- Cm .* transpose(f)     # Loewner matrix.

        # Solve least-squares problem to obtain weights:
        _, _, V = msvd0(A)
        w = V[:, m]

        # Compute poles, residues and zeros:
        pol, res, zer = _aaa_prz(z, f, w)
    end
    return z, f, w
end

# ------------------------------------------------------------------ AAA_AUTOZ
# Automated choice of sample set.
Base.@nospecializeinfer function _aaa_autoZ(@nospecialize(F), dom, tol, mmax, cleanup_flag, cleanup_tol, mmax_flag,
                    nlawson, dampratio, degree_flag, degree, sign_flag)
    isResolved = 0                            # Flag if function has been resolved
    local r, pol, res, zer, zj, fj, wj, errvec, Z
    for n in 5:14
        # Sample points (the shift enables us to do pretty well near poles):
        Z = linspace(dom[1] + 1.37e-8 * (dom[2] - dom[1]), dom[2] - 3.08e-9 * (dom[2] - dom[1]), 1 + 2^n)
        if degree_flag == 1
            r, pol, res, zer, zj, fj, wj, errvec = aaa(F, Z, "tol", tol,
                "mmax", mmax, "cleanup", cleanup_flag, "cleanuptol", cleanup_tol,
                "lawson", nlawson, "sign", sign_flag, "damping", dampratio,
                "degree", degree; nargout = 8)
        else
            r, pol, res, zer, zj, fj, wj, errvec = aaa(F, Z, "tol", tol,
                "mmax", mmax, "cleanup", cleanup_flag, "cleanuptol", cleanup_tol,
                "lawson", nlawson, "sign", sign_flag, "damping", dampratio; nargout = 8)
        end
        # Test if rational approximant is accurate:
        FZ = _approx_evalF(F, Z)
        abstol = tol * norm(FZ, Inf)

        # On Z(n):
        err1 = norm(FZ - r(Z), Inf)

        Zrefined = linspace(dom[1] + 1.37e-8 * (dom[2] - dom[1]), dom[2] - 3.08e-9 * (dom[2] - dom[1]),
                            mround(Int, 1.5 * (1 + 2^(n + 1))))
        err2 = norm(_approx_evalF(F, Zrefined) - r(Zrefined), Inf)
        if (err1 <= abstol) && (err2 <= abstol)
            # Final check that the function is resolved, inspired by sampleTest().
            # Pseudo random sample points in [-1, 1]:
            xeval = [-0.357998918959666, 0.036785641195074]
            # Scale to dom:
            xeval = (dom[2] - dom[1]) / 2 .* xeval .+ (dom[2] + dom[1]) / 2

            if norm(_approx_evalF(F, xeval) - r(xeval), Inf) <= abstol
                isResolved = 1
                break
            end
        end
    end

    if (isResolved == 0) && (mmax_flag == 0)
        cheb_warn("AAA:notResolved", "Function not resolved using $(length(Z)) pts.")
    end
    return r, pol, res, zer, zj, fj, wj, errvec
end

# ------------------------------------------------------------------------ PRZ
# Compute poles, residues, and zeros of rational fun in barycentric form
# (the local prz of aaa.m; unlike the top-level prz it does not remove zero
# weights).
function _aaa_prz(zj, fj, wj)
    # Compute poles via generalized eigenvalue problem:
    m = length(wj)
    B = eye(m + 1)
    B[1, 1] = 0
    E = [0 transpose(wj); ones(m) diagm(zj)]
    pol = _meigvals(E, B)
    pol = pol[.!isinf.(pol)]

    # Compute residues via formula for res of quotient of analytic functions:
    N = t -> mrecip.(t .- transpose(zj)) * (fj .* wj)
    Ddiff = t -> -(mrecip.(t .- transpose(zj)) .^ 2) * wj
    res = N(pol) ./ Ddiff(pol)

    # Compute zeros via generalized eigenvalue problem:
    E = [0 transpose(wj .* fj); ones(m) diagm(zj)]
    zer = _meigvals(E, B)
    zer = zer[.!isinf.(zer)]
    return pol, res, zer
end

# ------------------------------------------------------------------- DIFFBARY
# Evaluate at x the kth derivative of R = N/D in barycentric form (Schneider
# and Werner, Math. Comput. (1986)).
function _aaa_diffbary(x, zj, fj, wj, k = 1)
    if length(zj) <= 1                        # constant func
        return 0
    end
    Dfun = t -> begin
        s = 0
        for ii in eachindex(zj)
            s = s + wj[ii] / (t - zj[ii])
        end
        s
    end
    xx = x isa Number ? [x] : vec(x)
    T = promote_type(eltype(xx), eltype(zj), eltype(fj), eltype(wj), Float64)
    dRx = zeros(T, length(xx))
    for ixx in eachindex(xx)
        if minimum(abs.(xx[ixx] .- zj)) > 0  # usual points
            gam = (wj ./ (xx[ixx] .- zj)) / Dfun(xx[ixx])
            delk = fj
            local phik
            for ii in 0:k
                phik = transpose(gam) * delk
                delk = (delk .- phik) ./ (zj .- xx[ixx])
            end
            dRx[ixx] = phik * factorial(k)
        else                                  # at support point
            _, pos = mfindmin(abs.(xx[ixx] .- zj))
            gam = -wj / wj[pos]
            deleteat!(gam, pos)
            zjnow = deleteat!(copy(zj), pos)
            fjnow = deleteat!(copy(fj), pos)
            del = (fjnow .- fj[pos]) ./ (zjnow .- xx[ixx])
            delk = del
            phik = transpose(gam) * delk
            for ii in 1:k
                phik = transpose(gam) * delk
                delk = (delk .- phik) ./ (zjnow .- xx[ixx])
            end
            dRx[ixx] = phik * factorial(k)
        end
    end
    dRx = narrowreal(dRx)
    x isa Number && return dRx[1]
    return reshape(dRx, size(x))
end
