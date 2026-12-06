# Port of aaatrig.m: trigonometric AAA and AAA-Lawson rational approximation.

"""
    r = aaatrig(F, Z, form="odd", options...)
    r, pol, res, zer, zj, fj, wj, errvec, wt = aaatrig(F, Z, ...; nargout=9)

Port of aaatrig.m: trigonometric AAA (and AAA-Lawson) real or complex rational
approximation `r` (a function of a number or array), periodic with period
2*pi, to data `F` on the sample points `Z`.  `F` may be given by its values at
`Z`, or as a chebfun, a function, or a simple expression string such as
`"abs(tan(x/2))"`. Functions and expressions are evaluated pointwise. `form` is `"odd"`
(default, csc basis) or `"even"` (cot basis).  `Z` may contain `+1im*Inf`
and/or `-1im*Inf` to prescribe values at infinity.

With `nargout > 1` all outputs are returned as a tuple: poles `pol`, residues
`res` and zeros `zer` of `r` (repeated with period 2*pi), the support points
`zj`, values `fj` and weights `wj` of the barycentric representation, the
errors `errvec` of the AAA steps and the final Lawson weights `wt`.

Options (MATLAB names): `"tol"` (default 1e-13), `"degree"` N (type (N, N);
same as `"mmax"`, N+1), `"mmax"` (default 100), `"dom"` (default [0, 2*pi]; no
effect if Z is given), `"cleanup"` (`"off"` or 0), `"cleanuptol"`,
`"lawson"` NLAWSON.  If `"degree"` or `"mmax"` is given and `"lawson"` is not,
an adaptive Lawson iteration is used.  `aaatrig(F)` without Z resolves a
function on its domain (default [0, 2*pi]).

References: Nakatsukasa, Sete & Trefethen (2018); Nakatsukasa & Trefethen
(2020); P. J. Baddoo, "The AAAtrig algorithm for rational approximation of
periodic functions", SIAM J. Sci. Comp. (2021).
"""
Base.@nospecializeinfer function aaatrig(@nospecialize(F), @nospecialize(varargin...); nargout::Int = 1)
    # Parse inputs:
    numericData = _approx_isfloat(F)
    F, Z, M, form, dom, tol, mmax, cleanup_flag, cleanup_tol, needZ, mmax_flag, nlawson =
        _aaatrig_parseInputs(_approx_parseF(F), varargin...)

    if needZ == 1
        # Z was not provided.  Try to resolve F on its domain.
        out = _aaatrig_autoZ(F, form, dom, tol, mmax, cleanup_flag, cleanup_tol, mmax_flag, nlawson)
        nargout <= 1 && return out[1]
        return (out..., nothing)
    end

    return _aaatrig_fromSamples(F, Z, form, tol, mmax, cleanup_flag, cleanup_tol,
                                nlawson, numericData, nargout)
end

# Specialize the iteration on the samples. Callback types stay in _approx_evalF.
function _aaatrig_fromSamples(F, Z, form, tol, mmax, cleanup_flag, cleanup_tol,
                              nlawson, numericData, nargout)
    # Remove any infinite or NaN function values (avoid SVD failures):
    toKeep = .!isinf.(F)
    F = F[toKeep]
    Z = Z[toKeep]
    toKeep = .!isnan.(F)
    F = F[toKeep]
    Z = Z[toKeep]

    # Find sample points at infinity
    infP = findall(==(complex(0.0, Inf)), Z)
    infM = findall(==(complex(0.0, -Inf)), Z)
    finfP = F[infP]                           # value at +1i*Inf
    finfM = F[infM]                           # value at -1i*Inf
    rm = sort([infP; infM])
    F = deleteat!(copy(F), rm)
    Z = deleteat!(copy(Z), rm)
    hasInf = !isempty(finfP) || !isempty(finfM)
    if form == "even" && length(finfP) + length(finfM) == 2 && finfP[1] != finfM[1]
        cheb_error("", "The even representation must take the same values at +/-i*Inf.")
    end

    # Define basis functions
    cst = form == "even" ? cot : csc

    # Project sample points onto a single period window
    Z = Z .- 2 * pi .* floor.(real.(Z ./ (2 * pi)))

    # Remove repeated elements of Z and corresponding elements of F:
    Z, uni = _approx_uniquestable(Z)
    F = F[uni]

    M = length(Z)

    # A single nonzero barycentric weight represents constant data exactly.
    # The zeros of its basis function cancel from the numerator and denominator.
    # Preserve the original two-point representation for numeric samples.
    if M > 0 && !(numericData && M == 2) &&
       all(==(F[1]), F) && all(==(F[1]), finfP) && all(==(F[1]), finfM)
        zj, fj, wj = Z[1:1], F[1:1], [1.0]
        scalar = z -> isfinite(z) ? fj[1] : revaltrig(z, zj, fj, wj, form)
        r = z -> z isa Number ? scalar(z) : map(scalar, z)
        nargout <= 1 && return r
        return (r, ComplexF64[], ComplexF64[], ComplexF64[], zj, fj, wj, [0.0], fill(NaN, M))
    end

    # Relative tolerance:
    reltol = tol * norm(F, Inf)

    # Initialization for AAA iteration:
    J = collect(1:M)
    zj = eltype(Z)[]
    fj = eltype(F)[]
    TC = typeof(cst(zero(eltype(Z)) + 1))
    C = zeros(TC, M, 0)
    errvec = Float64[]
    R = fill(mean(F), M)
    local wj, maxerr

    # AAA iteration:
    for m in 1:mmax
        # Select next support point where error is largest:
        _, jj = mfindmax(abs.(F .- R))        # Select next support point.
        push!(zj, Z[jj])                      # Update support points.
        push!(fj, F[jj])                      # Update data values.
        deleteat!(J, findall(==(jj), J))      # Update index vector.
        C = hcat(C, cst.((Z .- Z[jj]) ./ 2))
        # Compute weights:
        A = F .* C .- C .* transpose(fj)      # Loewner matrix SF*C - C*Sf.
        # Add value(s) at infinity to least-squares problem
        Jv = copy(J)
        if hasInf
            if form == "odd"
                if !isempty(finfP)
                    A = [A; (finfP[1] .- transpose(fj)) .* exp.(-1im .* transpose(zj) ./ 2)]
                    push!(Jv, size(A, 1))
                end
                if !isempty(finfM)
                    A = [A; (finfM[1] .- transpose(fj)) .* exp.(1im .* transpose(zj) ./ 2)]
                    push!(Jv, size(A, 1))
                end
            elseif form == "even"
                A = [A; (finfP[1] .- transpose(fj))]
                push!(Jv, size(A, 1))
            end
        end
        _, _, V = msvd0(A[Jv, :])             # Reduced SVD.
        wj = V[:, m]                          # weight vector = min sing vector
        # Rational approximant on Z:
        N = C * (wj .* fj)                    # Numerator
        D = C * wj                            # Denominator
        R = Vector{promote_type(eltype(F), eltype(N))}(F)
        R[J] = N[J] ./ D[J]

        # Error in the sample points and at infinity:
        err = F - R
        if hasInf
            if form == "odd"
                if !isempty(finfP)
                    e = exp.(-1im .* transpose(zj) ./ 2)
                    errInfP = finfP[1] - ((transpose(fj) .* e) * wj)[1] / (e * wj)[1]   # error at +1i*infinity
                    err = [err; errInfP]
                end
                if !isempty(finfM)
                    e = exp.(1im .* transpose(zj) ./ 2)
                    errInfM = finfM[1] - ((transpose(fj) .* e) * wj)[1] / (e * wj)[1]   # error at -1i*infinity
                    err = [err; errInfM]
                end
            elseif form == "even"
                errInf = finfP[1] - (transpose(fj) * wj) / sum(wj)   # error at +/-1i*infinity
                err = [err; errInf]
            end
        end
        maxerr = norm(err, Inf)
        push!(errvec, maxerr)
        # Check if converged:
        if maxerr <= reltol
            break
        end
    end

    maxerrAAA = maxerr                        # error at end of AAA

    # When M == 2, one weight is zero and r is constant.
    # To obtain a good approximation, interpolate in both sample points.
    if M == 2
        zj = copy(Z)
        fj = copy(F)
        wj = [1.0, -1.0]
        wj = wj / norm(wj)                    # Impose norm(w) = 1 for consistency.
        if length(errvec) < 2
            append!(errvec, zeros(2 - length(errvec)))
        end
        errvec[2] = 0
        maxerrAAA = 0.0
    end

    # Lawson iteration (barycentric IRLS).
    wj0 = wj
    fj0 = fj                                  # Save parameters in case Lawson fails
    wt = fill(NaN, M)
    wt_new = ones(M)
    if nlawson > 0                            # Lawson iteration
        if hasInf
            cheb_warn("", "Specifying the function values at infinity is not currently compatible with Lawson iteration.")
        end
        maxerrold = maxerrAAA
        maxerr = maxerrold
        nj = length(zj)
        A = zeros(promote_type(TC, eltype(F)), M, 2 * nj)
        for j in 1:nj                         # Cauchy/Loewner matrix
            A[:, 2j-1] = cst.((Z .- zj[j]) ./ 2)
            A[:, 2j] = F .* cst.((Z .- zj[j]) ./ 2)
        end
        for j in 1:nj
            i = findall(==(zj[j]), Z)         # support pt rows are special
            A[i, :] .= 0
            A[i, 2j-1] .= 2
            A[i, 2j] = 2 .* F[i]
        end
        stepno = 0
        local c
        while ((nlawson < Inf) && (stepno < nlawson)) ||
              ((nlawson == Inf) && (stepno < 20)) ||
              ((nlawson == Inf) && (maxerr / maxerrold < 0.999) && (stepno < 1000))
            stepno += 1
            wt = wt_new
            _, _, V = msvd0(sqrt.(wt) .* A)
            c = V[:, end]
            denom = zeros(M)
            num = zeros(M)
            for j in 1:nj
                denom = denom .+ c[2j] .* cst.((Z .- zj[j]) ./ 2)
                num = num .- c[2j-1] .* cst.((Z .- zj[j]) ./ 2)
            end
            R = num ./ denom
            for j in 1:nj
                i = findall(==(zj[j]), Z)     # support pt rows are special
                R[i] .= -c[2j-1] / c[2j]
            end
            err = F - R
            abserr = abs.(err)
            wt_new = wt .* abserr
            wt_new = wt_new / norm(wt_new, Inf)
            maxerrold = maxerr
            maxerr = mmaximum(abserr)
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

    # Construct function handle:
    r = _aaatrig_rhandle(zj, fj, wj, form)

    # Compute poles, residues and zeros:
    pol, res, zer = prztrig(zj, fj, wj, form)

    if cleanup_flag == 1 && nlawson == 0      # Remove Froissart doublets
        r, pol, res, zer, zj, fj, wj = _aaatrig_cleanuptrig(r, form, finfP, finfM,
            pol, res, zer, zj, fj, wj, Z, F, cleanup_tol)
    end

    nargout <= 1 && return r
    return (r, pol, res, zer, zj, fj, wj, errvec, wt)
end

_aaatrig_rhandle(zj, fj, wj, form) = zz -> revaltrig(zz, zj, fj, wj, form)

# ---------------------------------------------------------------- parseInputs
Base.@nospecializeinfer function _aaatrig_parseInputs(@nospecialize(F), @nospecialize(varargin...))
    args = collect(Any, varargin)
    # Check if F is empty:
    if F === nothing || (F isa AbstractArray && isempty(F)) || (F isa ChebFun && isempty(F))
        cheb_error("CHEBFUN:aaatrig:emptyF", "No function given.")
    elseif F isa ChebFun
        if numColumns(F) != 1
            cheb_error("CHEBFUN:aaatrig:nColF", "Input chebfun must have one column.")
        end
    end

    # Sample points:
    Z = nothing
    if !isempty(args) && _approx_isfloat(args[1])
        # Z is given.
        Z = args[1]
        if isempty(Z)
            cheb_error("CHEBFUN:aaatrig:emptyZ", "If sample set is provided, it must be nonempty.")
        end
        popfirst!(args)
    end

    # Set defaults for other parameters:
    tol = 1e-13          # Relative tolerance.
    mmax = 100           # Maximum number of terms.
    cleanup_tol = 1e-13  # Cleanup tolerance.
    nlawson = Inf        # number of Lawson steps (Inf means adaptive)
    # Domain:
    dom = F isa ChebFun ? F.domain[[1, end]] : [0.0, 2 * pi]
    cleanup_flag = 1     # Cleanup on.
    mmax_flag = 0        # Checks if mmax manually specified.
    cleanup_set = 0      # Checks if cleanup_tol manually specified.
    form = "odd"
    _isscalarfloat(v) = v isa Real && !(v isa Bool)
    # Check if parameters have been provided:
    while !isempty(args)
        key = args[1]
        val = length(args) >= 2 ? args[2] : nothing
        if mstrncmpi(key, "even", 4)
            form = "even"
            popfirst!(args)
            continue
        elseif mstrncmpi(key, "odd", 3)
            form = "odd"
            popfirst!(args)
            continue
        elseif mstrncmpi(key, "tol", 3)
            if _isscalarfloat(val)
                tol = float(val)
                if cleanup_set == 0 && tol > 0   # If not manually set, set cleanup_tol to tol.
                    cleanup_tol = tol
                end
            end
        elseif mstrncmpi(key, "degree", 6)
            if _isscalarfloat(val)
                if (mmax_flag == 1) && (mmax != val + 1)
                    cheb_error("CHEBFUN:aaatrig:degmmaxmismatch", " mmax must equal degree+1.")
                end
                mmax = val + 1
                mmax_flag = 1
            end
        elseif mstrncmpi(key, "mmax", 4)
            if _isscalarfloat(val)
                if (mmax_flag == 1) && (mmax != val)
                    cheb_error("CHEBFUN:aaatrig:degmmaxmismatch", " mmax must equal degree+1.")
                end
                mmax = val
                mmax_flag = 1
            end
        elseif mstrncmpi(key, "lawson", 6)
            if _isscalarfloat(val)
                nlawson = val
            end
        elseif mstrncmpi(key, "dom", 3)
            if val isa AbstractVector{<:Real} && length(val) == 2
                dom = Float64.(collect(val))
            end
            if F isa ChebFun
                if dom != F.domain[[1, end]]
                    cheb_warn("CHEBFUN:aaatrig:dom", "Given domain does not match the domain of the chebfun.\nResults may be inaccurate.")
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
            end
        else
            cheb_error("CHEBFUN:aaatrig:UnknownArg", "Argument unknown.")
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
                cheb_error("CHEBFUN:aaatrig:lengthFZ", "Inputs F and Z must have the same length.")
            end
        else
            cheb_error("CHEBFUN:aaatrig:UnknownF", "Input for F not recognized.")
        end
    else
        # Z was not given.  Set flag that Z needs to be determined.
        needZ = 1
        Z = Float64[]
        M = 0
    end

    if mmax_flag == 0 && (nlawson == Inf)
        nlawson = 0
    end

    return F, Z, M, form, dom, tol, mmax, cleanup_flag, cleanup_tol, needZ, mmax_flag, nlawson
end

# -------------------------------------------------------------------- cleanup
# Remove spurious pole-zero pairs.  (In June 2022 the residue size test was
# changed to be relative to the distance to the approximation set Z.)
function _aaatrig_cleanuptrig(r, form, finfP, finfM, pol, res, zer, z, f, w, Z, F, cleanup_tol)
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
        # Nothing to do.
        return r, pol, res, zer, z, f, w
    elseif ni == 1
        cheb_warn("CHEBFUN:aaatrig:Froissart", "1 Froissart doublet")
    else
        cheb_warn("CHEBFUN:aaatrig:Froissart", "$(ni) Froissart doublets")
    end
    # For each spurious pole find and remove closest support point.
    z = copy(z)
    f = copy(f)
    for j in 1:ni
        # Find the closest support point modulo the period
        np = fix.(real.((z .- pol[ii[j]]) ./ pi))
        azp = abs.(z .- (pol[ii[j]] .+ np .* 2 .* pi))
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

    # Define basis functions
    cst = form == "even" ? cot : csc

    # Build Loewner matrix:
    Cm = cst.((Z .- transpose(z)) ./ 2)       # Cauchy matrix.
    A = F .* Cm .- Cm .* transpose(f)         # Loewner matrix.

    # Enforce value(s) at infinity
    if !isempty(finfP) || !isempty(finfM)
        if form == "odd"
            if !isempty(finfP)
                A = [A; (finfP[1] .- transpose(f)) .* exp.(-1im .* transpose(z) ./ 2)]
            end
            if !isempty(finfM)
                A = [A; (finfM[1] .- transpose(f)) .* exp.(1im .* transpose(z) ./ 2)]
            end
        elseif form == "even"
            A = [A; (finfP[1] .- transpose(f))]   # Add a row to A to enforce behaviour at infinity.
        end
    end

    # Solve least-squares problem to obtain weights:
    _, _, V = msvd0(A)
    w = V[:, m]

    # Build function handle and compute poles, residues and zeros:
    r = _aaatrig_rhandle(z, f, w, form)
    pol, res, zer = prztrig(z, f, w, form)
    return r, pol, res, zer, z, f, w
end

# ------------------------------------------------ Automated choice of sample set
Base.@nospecializeinfer function _aaatrig_autoZ(@nospecialize(F), form, dom, tol, mmax, cleanup_flag, cleanup_tol, mmax_flag, nlawson)
    isResolved = 0                            # Flag if function has been resolved
    local r, pol, res, zer, zj, fj, wj, errvec, Z
    for n in 5:14
        # Sample points (the shift enables us to do pretty well near poles):
        Z = linspace(dom[1] + 1.37e-7 * (dom[2] - dom[1]), dom[2], 2 + 2^n)
        Z = Z[1:end-1]
        r, pol, res, zer, zj, fj, wj, errvec = aaatrig(F, Z, form, "tol", tol,
            "mmax", mmax, "cleanup", cleanup_flag, "cleanuptol", cleanup_tol,
            "lawson", nlawson; nargout = 8)

        # Test if rational approximant is accurate:
        FZ = _approx_evalF(F, Z)
        reltol = tol * norm(FZ, Inf)

        # On Z(n):
        err1 = norm(FZ - r(Z), Inf)
        Zrefined = linspace(dom[1] + 1.37e-8 * (dom[2] - dom[1]), dom[2] - 3.08e-9 * (dom[2] - dom[1]),
                            1 + mround(Int, 1.5 * (1 + 2^(n + 1))))
        Zrefined = Zrefined[1:end-1]
        err2 = norm(_approx_evalF(F, Zrefined) - r(Zrefined), Inf)

        if (err1 <= reltol) && (err2 <= reltol)
            # Final check that the function is resolved, inspired by sampleTest().
            # Pseudo random sample points in [-1, 1]:
            xeval = [-0.357998918959666, 0.036785641195074]
            # Scale to dom:
            xeval = (dom[2] - dom[1]) / 2 .* xeval .+ (dom[2] + dom[1]) / 2

            if norm(_approx_evalF(F, xeval) - r(xeval), Inf) <= reltol
                isResolved = 1
                break
            end
        end
    end

    if (isResolved == 0) && (mmax_flag == 0)
        cheb_warn("CHEBFUN:aaatrig:notResolved", "Function not resolved using $(length(Z)) pts.")
    end
    return r, pol, res, zer, zj, fj, wj, errvec
end
