# Port of @chebfun/changeTech.m, sample.m, simplify.m, truncate.m and
# update.m.

"""
    f = changeTech(f, newtech)

Port of @chebfun/changeTech.m: convert the ChebFun `f` to the technology
`newtech` (e.g. `ChebTech2`, `TrigTech`), by reconstructing it.
"""
function changeTech(f::ChebFun, newtech)
    if isempty(f)
        return f
    end
    newtech = _pref_techtype(newtech)
    if get(f.funs[1], :tech) !== newtech
        return chebfun(f, f.domain, "tech", newtech)
    end
    return f
end

"""
    vals = sample(f, n)
    vals, pts, ... = sample(f, n; nargout = k)

Port of @chebfun/sample.m: sample a ChebFun with a single FUN on an
"appropriate" grid (see `sample` for the FUN).
"""
function sample(f::ChebFun, varargin...; nargout::Int = 1)
    if length(f.funs) > 1
        cheb_error("CHEBFUN:CHEBFUN:sample:multipleFuns",
                   "SAMPLE is not supported for CHEBFUN objects with several FUNs.")
    end
    return sample(f.funs[1], varargin...; nargout = nargout)
end

"""
    g = simplify(f, tol, "globaltol")

Port of @chebfun/simplify.m: remove small trailing coefficients of the FUNs
of `f` (tolerance `tol`, default `chebfunpref().techPrefs.chebfuneps`, or the
`chebfuneps` of a ChebfunPref `tol`).  The tolerance of each FUN is scaled by
the ratio of the global vscale to its local vscale (per column, or over all
columns with `"globaltol"`).
"""
function simplify(F::Union{ChebFun,Quasimatrix}, tol = nothing, useGlobalTol = nothing)
    # Deal with transposed chebfuns:
    isTrans = F isa ChebFun ? F.isTransposed : F.columns[1].isTransposed
    if isTrans
        F = transpose(F)
    end

    # Parse inputs:
    if tol === nothing || (tol isa AbstractArray && isempty(tol))
        tol = chebfunpref().techPrefs.chebfuneps
    elseif tol isa ChebfunPref
        tol = tol.techPrefs.chebfuneps
    end

    if useGlobalTol === nothing || (useGlobalTol isa AbstractArray && isempty(useGlobalTol))
        useGlobalTol = false
    else
        useGlobalTol = (useGlobalTol isa AbstractString || useGlobalTol isa Symbol) &&
                       String(useGlobalTol) == "globaltol"
    end

    if F isa ChebFun
        # Get the vscales:
        vscaleLocal = _get_mat(get(F, "vscale-local", 2))
        vscaleGlobal = mmaxdim(vscaleLocal, 1)
        if useGlobalTol
            vscaleGlobal = fill(mmaximum(vec(vscaleGlobal)), size(vscaleGlobal))
        end

        # Simplify each FUN:
        F = copy(F)
        funs = copy(F.funs)
        for k in eachindex(funs)
            tolk = tol .* vscaleGlobal ./ vscaleLocal[k:k, :]
            funs[k] = simplify(funs[k], tolk)
        end
        F.funs = funs
    else
        # Get the vscales:
        vscaleLocal = get(F, "vscale-local", 0)
        m = length(vscaleLocal)
        if useGlobalTol
            vscaleGlobal = fill(mmaximum(vec(collect(vscale(F)))), m)
        else
            vscaleGlobal = zeros(m)
            for j in 1:m
                vscaleGlobal[j] = mmaximum(vec(_get_cell2mat(_get_colcell(vscaleLocal[j]))))
            end
        end

        # Simplify each FUN in each column:
        cols = copy(F.columns)
        for j in 1:m
            Fj = copy(cols[j])
            funs = copy(Fj.funs)
            vl = _get_colcell(vscaleLocal[j])
            for k in eachindex(funs)
                toljk = tol * vscaleGlobal[j] ./ vl[k]
                funs[k] = simplify(funs[k], toljk)
            end
            Fj.funs = funs
            cols[j] = Fj
        end
        F = Quasimatrix(cols)
    end

    # Deal with transposed chebfuns:
    if isTrans
        F = transpose(F)
    end
    return F
end
_get_colcell(c::AbstractMatrix{Any}) = c
_get_colcell(c) = reshape(Any[c...], :, 1)

"""
    g = truncate(f, n)

Port of @chebfun/truncate.m: the ChebFun with the first `n` Chebyshev (or
Fourier, for a periodic `f`) coefficients of `f`, computed by `chebcoeffs`
(`trigcoeffs`), i.e., by projection rather than interpolation.
"""
function Base.truncate(f::ChebFun, n)
    # Map to [-1, 1]:
    dom = f.domain[[1, end]]
    if any(dom .!= [-1.0, 1.0])
        f = newDomain(f, [-1.0, 1.0])
    end

    # Compute the coefficients:
    tech = get(f.funs[1], :tech)
    if tech === TrigTech
        c = trigcoeffs(f, n)
    else
        c = chebcoeffs(f, n)
    end

    # Construct the new chebfun:
    pref = chebfunpref()
    pref.tech = tech
    g = chebfun(c, "coeffs", pref)

    # Map back to dom:
    if any(dom .!= [-1.0, 1.0])
        g = newDomain(g, dom)
    end
    return g
end

"""
    chebfun_update(args...)

Port of the static method `chebfun.update` (MATLAB updates the Chebfun
installation from GitHub).  The options are parsed as in MATLAB; in Julia,
Chebfun.jl is updated with the package manager (`Pkg.update("Chebfun")`), so
this only prints that advice.
"""
function chebfun_update(varargin...)
    version = "release"
    for v in varargin
        if _chebfun_streq(v, ("release", "stable"))
            version = "stable"
        elseif _chebfun_streq(v, ("devel", "development", "nightly", "dev"))
            version = "development"
        elseif _chebfun_streq(v, ("--force", "--f", "--backup"))
            # (no-op in Julia)
        else
            cheb_error("CHEBFUN:updateChebfun:unknown", "Unknown input $(v).")
        end
    end
    println("Chebfun.jl is a Julia package: update it with the package manager, " *
            "e.g. `using Pkg; Pkg.update(\"Chebfun\")` ($(version) version requested).")
    return nothing
end
