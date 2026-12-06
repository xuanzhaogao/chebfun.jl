# Port of @chebfun3/chebfun3.m (constructor entry), constructor.m,
# chebfun3f.m, chebfun3double.m, chebfun3classic.m and the private
# sampleTest.m / singleSignTest.m; top-level chebfun3eps.m.

# ------------------------------------------------------------ chebfun3eps ---
"""
    chebfun3eps()
    chebfun3eps(val)
    chebfun3eps("factory")

Port of chebfun3eps.m: return (no argument) or set the default value of the
`cheb3Prefs.chebfun3eps` preference (`"factory"` restores the factory value).
"""
chebfun3eps() = chebfunpref().cheb3Prefs.chebfun3eps
function chebfun3eps(val)
    if val isa Union{AbstractString,Symbol} && lowercase(String(val)) == "factory"
        chebfunpref_setDefaults([:cheb3Prefs, :chebfun3eps], "factory")
    else
        if val isa AbstractString
            v = tryparse(Float64, val)
            v === nothing && (v = chebfun_str2op(val))
            val = v
        end
        if val isa Number
            chebfunpref_setDefaults([:cheb3Prefs, :chebfun3eps], val)
        else
            cheb_error("CHEBFUN:chebfun3eps:unknownOption", "Unknown CHEBFUN3EPS option.")
        end
    end
    return nothing
end

# ------------------------------------------------------ op evaluation -------
# MATLAB `feval(op, xx, yy, zz)` for a (vectorised) function handle of three
# variables: VecOps and chebfun3 objects are called on whole arrays, other
# callables are evaluated pointwise.
_c3evalop(op::VecOp, x, y, z) = _c3fillsize(op.f(x, y, z), x)
_c3evalop(op::Number, x, y, z) = x isa Number ? op : fill(op, size(x))
_c3evalop(op, x, y, z) = _c3evalpt.(Ref(op), x, y, z)
# Pointwise evaluation; as MATLAB, a real argument outside the domain of a
# real function gives NaN or a complex value (see `_evalpt` in compat/ops.jl).
function _c3evalpt(op, x, y, z)
    try
        return op(x, y, z)
    catch e
        (e isa DomainError && x isa Real && y isa Real && z isa Real) || rethrow()
        v = try
            op(complex(float(x)), complex(float(y)), complex(float(z)))
        catch
            return NaN
        end
        return _evalpt_narrow(v)
    end
end
_c3fillsize(v::Number, x::AbstractArray) = fill(v, size(x))
_c3fillsize(v, x) = v

# Port of the subfunction `evaluate` of chebfun3f.m / chebfun3classic.m: wrap
# the function handle in a FOR loop if the vectorize flag is on.
@noinline function _chebfun3_evaluate(oper::F, xx, yy, zz, flag) where {F}
    if flag == 1
        # Only the explicit vectorize option uses the scalar sampling loops.
        return Base.inferencebarrier(_chebfun3_evaluate_scalar)(oper, xx, yy, zz)
    end
    vals = _c3evalop(oper, xx, yy, zz)
    if vals isa AbstractArray && xx isa AbstractArray && _c3sizediff(vals, xx)
        # Necessary especially when a CHEBFUN2 is made out of a CHEBFUN3.
        vals = permutedims(vals)
    end
    return vals
end

function _chebfun3_evaluate_scalar(oper::F, xx, yy, zz) where {F}
    if xx isa Number && yy isa Number && zz isa Number
        return _c3evalop(oper, xx, yy, zz)
    elseif _c3isvector(xx) && _c3isvector(yy) && _c3isvector(zz)
        xv = vec(xx); yv = vec(yy); zv = vec(zz)
        vals = [_c3evalop(oper, xv[ii], yv[ii], zv[ii]) for ii in eachindex(xv)]
        return reshape(vals, size(xx))
    else
        n1 = size(xx, 1); n2 = size(yy, 2); n3 = size(zz, 3)
        return [_c3evalop(oper, xx[ii, 1, 1], yy[1, jj, 1], zz[1, 1, kk])
                for ii in 1:n1, jj in 1:n2, kk in 1:n3]
    end
end
# MATLAB isvector: 2D with one dimension equal to 1.
_c3isvector(x::Number) = true
_c3isvector(x::AbstractVector) = true
_c3isvector(x::AbstractArray) = _c3ndims(x) == 2 && (size(x, 1) == 1 || size(x, 2) == 1)

# ---------------------------------------------------------- constructor -----
"""
    f = chebfun3(op)
    f = chebfun3(op, [a, b, c, d, e, g])
    f = chebfun3(op, ..., "eps", ep)
    f = chebfun3(op, ..., [m, n, p])
    f = chebfun3(op, ..., "rank", [rx, ry, rz])
    f = chebfun3(op, ..., "trig")   (or "periodic")
    f = chebfun3(T)                 (T a discrete tensor of values)
    f = chebfun3(T, "equi")
    f = chebfun3(C, "coeffs")
    f = chebfun3(op, ..., "classic")

Construct a `ChebFun3` (port of the MATLAB `chebfun3` constructor),
representing `op` on the cuboid `[a,b] x [c,d] x [e,g]` (default
`[-1,1]^3`) in low-rank Tucker format.

`op` may be a Julia function of three variables (evaluated pointwise,
e.g. `(x, y, z) -> cos(x*y*z)`), a `VecOp` wrapping a function that is
called on whole arrays of points, a string such as `"cos(x+z) + sin(x.*y.*z)"`
(simple MATLAB expressions only), a number, or a discrete tensor of values at
tensor Chebyshev points of the 2nd kind (`ndgrid` ordering; `"equi"` for
equispaced points, `"coeffs"` for a tensor of Chebyshev coefficients).

`[m, n, p]` gives a fixed degree (length `m` in x, ...); `"rank"` fixes the
Tucker rank; `"trig"` uses Fourier technology; `"eps", ep` sets the
`chebfun3eps` tolerance.  By default the algorithm of Dolgov, Kressner and
Stroessner (chebfun3f) is used; `"classic"` selects the slice-Tucker
algorithm of Hashemi and Trefethen; `"fiberDim", k` and `"vectorize"` are
accepted as in MATLAB.  A `ChebfunPref` may be passed as well.

`chebfun3()` is the empty chebfun3.
"""
Base.@nospecializeinfer function chebfun3(@nospecialize(varargin...))
    if isempty(varargin) || _c3isemptyarg(varargin[1])
        return ChebFun3()
    end
    return _chebfun3_constructor(ChebFun3(), varargin...)
end
_c3isemptyarg(x::AbstractArray) = isempty(x)
_c3isemptyarg(x::Nothing) = true
_c3isemptyarg(x::ChebFun3) = isempty(x)
_c3isemptyarg(x) = false

# Port of @chebfun3/constructor.m.
Base.@nospecializeinfer function _chebfun3_constructor(f::ChebFun3, @nospecialize(op), @nospecialize(varargin...))
    op, dom, pref, fiberDim, vectorize, isEqui, fixedRank = _chebfun3_parseInputs(op, varargin...)

    # The 'equi' flag can be used only with numeric data:
    if isEqui && !_c3isdouble(op)
        cheb_error("CHEBFUN:CHEBFUN3:constructor:equi",
                   "The EQUI flag is valid only when constructing from numeric data")
    end

    if op isa ChebFun3                   # CHEBFUN3( CHEBFUN3 )
        return op
    elseif _c3isdouble(op)               # CHEBFUN3( DOUBLE )
        f = _chebfun3_chebfun3double(f, op, dom, pref, isEqui)
    elseif lowercase(String(pref.cheb3Prefs.constructor)) == "classic"
        f = _chebfun3_chebfun3classic(f, op, pref, dom, vectorize, fiberDim)
    else
        f = _chebfun3_chebfun3f(f, op, pref, dom, vectorize)
    end

    if fixedRank !== 0 && !(fixedRank isa Number && fixedRank == 0)
        # Simplify the rank if requested.
        f = _chebfun3_fixTheRank(f, fixedRank)
    end
    return f
end

_c3isdouble(x) = x isa Number || x isa AbstractArray{<:Number}
_c3streq(a, s::AbstractString) = (a isa AbstractString || a isa Symbol) && lowercase(String(a)) == lowercase(s)
_c3streq(a, ss::Tuple) = any(s -> _c3streq(a, s), ss)

Base.@nospecializeinfer function _chebfun3_parseInputs(@nospecialize(op), @nospecialize(varargin...))
    vectorize = false
    isEqui = false
    isCoeffs = false
    fixedRank = 0
    pref = chebfunpref()
    fiberDim = nothing
    dom = [-1.0, 1.0, -1.0, 1.0, -1.0, 1.0]

    # Preferences structure given?
    args = Any[varargin...]
    isPref = findall(p -> p isa ChebfunPref, args)
    if !isempty(isPref)
        pref = copy(args[isPref[1]])
        deleteat!(args, isPref)
    end

    if op isa AbstractString               # CHEBFUN3( CHAR )
        op = _chebfun3_str2op(op)
    end

    for k in eachindex(args)
        a = args[k]
        if _c3streq(a, ("trig", "periodic"))
            pref.tech = TrigTech
        elseif _c3streq(a, "eps")
            pref.cheb3Prefs.chebfun3eps = args[k+1]
        elseif _c3streq(a, "classic")
            pref.cheb3Prefs.constructor = "classic"
        elseif _c3streq(a, "chebfun3f")
            pref.cheb3Prefs.constructor = "chebfun3f"
        elseif _c3streq(a, "rank")         # rank is specified.
            fixedRank = args[k+1]
        elseif a isa Number || a isa AbstractArray{<:Number}
            if length(a) == 6              # domain is specified.
                dom = Float64.(vec(collect(a)))
            elseif length(a) == 3          # length is specified.
                if k > 1 && _c3streq(args[k-1], "rank")
                    # Rank is specified, not length. Don't confuse them.
                    continue
                else
                    # Interpret this as the user wants a fixed degree chebfun3
                    # on the domain DOM.
                    len = Int.(vec(collect(a)))
                    xx, yy, zz = chebpts3(len[1], len[2], len[3], dom)
                    op = _c3evalop(op, xx, yy, zz)
                end
            end
        elseif _c3streq(a, "fiberDim")
            fiberDim = args[k+1]
        elseif _c3streq(a, ("vectorize", "vectorise"))
            vectorize = true
        elseif _c3streq(a, "coeffs")
            isCoeffs = true
        elseif _c3streq(a, "equi")
            isEqui = true
        end
    end

    if isCoeffs
        op = coeffs2vals(ChebFun3, op)
    end

    # If the vectorize flag is off, do we need to give user a warning?
    if !vectorize && !_c3isdouble(op)      # another check
        vectorize, op = _chebfun3_vectorCheck(op, dom)
    end

    return op, dom, pref, fiberDim, vectorize, isEqui, fixedRank
end

Base.@nospecializeinfer function _chebfun3_vectorCheck(@nospecialize(op), dom)
    # Check for cases like op = @(x,y,z) x*y^2*z
    vectorize = false
    xx, yy, zz = _c3ndgrid(dom[1:2], dom[3:4], dom[5:6])
    A = try
        _c3evalop(op, xx, yy, zz)
    catch err
        err isa InterruptException && rethrow()
        _chebfun3_throwVectorWarning()
        vectorize = true
        return vectorize, op
    end
    if any(isinf, A)
        cheb_error("CHEBFUN:CHEBFUN3:constructor:inf", "Function returned INF when evaluated")
    elseif any(isnan, A)
        cheb_error("CHEBFUN:CHEBFUN3:constructor:nan", "Function returned NaN when evaluated")
    end
    if A isa Number || length(A) == 1
        op0 = op
        op = VecOp((x, y, z) -> _c3evalop(op0, x, y, z) .+ 0 .* x .+ 0 .* y .+ 0 .* z)
    end
    return vectorize, op
end

function _chebfun3_throwVectorWarning()
    cheb_warn("CHEBFUN:CHEBFUN3:constructor:vectorize",
              "Function did not correctly evaluate on an array.\n" *
              "Turning on the 'vectorize' flag. Did you intend this?\n" *
              "Use the 'vectorize' flag in the CHEBFUN3 constructor\n" *
              "call to avoid this warning message.")
end

# OP = STR2OP(OP), finds independent variables in a string and returns an op
# handle than can be evaluated (pointwise).
function _chebfun3_str2op(op::AbstractString)
    expr = _str2op_parse(op)
    vars = String[]
    _str2op_symvar!(vars, expr, false)
    vars = sort(unique(vars))
    numVars = length(vars)
    if numVars == 0
        c = Core.eval(_ChebfunStrOps, expr)
        return (x, y, z) -> c
    elseif numVars <= 3
        names = Symbol.(vars)
        dummies = (:myVarAlpha, :myVarBeta, :myVarGamma)
        argnames = [k <= numVars ? names[k] : dummies[k] for k in 1:3]
        fn = Core.eval(_ChebfunStrOps, Expr(:->, Expr(:tuple, argnames...), expr))
        return (x, y, z) -> Base.invokelatest(fn, x, y, z)
    else
        cheb_error("CHEBFUN:CHEBFUN3:constructor:str2op:depvars",
                   "Too many independent variables in string input.")
    end
end

# Fix the rank of a CHEBFUN3. Used for calls to constructor with specified rank.
function _chebfun3_fixTheRank(f::ChebFun3, fixedRank)
    fixedRank = collect(vec([fixedRank;]))
    if any(fixedRank .< 0)
        cheb_error("CHEBFUN:CHEBFUN3:constructor:fixTheRank:negative",
                   "Ranks should all be nonnegative.")
    elseif all(fixedRank .!= 0)
        f = copy(f)
        r1, r2, r3 = rank(f; nargout = 3)
        t1 = Int(fixedRank[1]); t2 = Int(fixedRank[2]); t3 = Int(fixedRank[3])

        # What to do with cols?
        if r1 > t1
            # Truncate cols:
            f.cols = f.cols[:, 1:t1]
            f.core = f.core[1:t1, :, :]
            r1 = t1
        elseif r1 < t1
            # Pad cols with appropriate number of zero cols:
            zCols = chebfun(0, f.cols.domain)
            for jj in r1:t1-1
                f.cols = hcat(f.cols, zCols)
            end
            tempCore = zeros(eltype(f.core), t1, r2, r3)
            tempCore[1:r1, :, :] = f.core[1:r1, 1:r2, 1:r3]
            f.core = tempCore
            r1 = t1
        end

        # What to do with rows?
        if r2 > t2
            f.rows = f.rows[:, 1:t2]
            f.core = f.core[:, 1:t2, :]
            r2 = t2
        elseif r2 < t2
            zRows = chebfun(0, f.rows.domain)
            for jj in r2:t2-1
                f.rows = hcat(f.rows, zRows)
            end
            tempCore = zeros(eltype(f.core), r1, t2, r3)
            tempCore[:, 1:r2, :] = f.core[1:r1, 1:r2, 1:r3]
            f.core = tempCore
            r2 = t2
        end

        # What to do with tubes?
        if r3 > t3
            f.tubes = f.tubes[:, 1:t3]
            f.core = f.core[:, :, 1:t3]
        elseif r3 < t3
            zTubes = chebfun(0, f.tubes.domain)
            for jj in r3:t3-1
                f.tubes = hcat(f.tubes, zTubes)
            end
            tempCore = zeros(eltype(f.core), r1, r2, t3)
            tempCore[:, :, 1:r3] = f.core[1:r1, 1:r2, 1:r3]
            f.core = tempCore
        end
    end
    return f
end

# =============================================================== chebfun3f ===
# Port of @chebfun3/chebfun3f.m: the default constructor (Dolgov, Kressner,
# Stroessner, SISC 43 (2021)).
Base.@nospecializeinfer function _chebfun3_chebfun3f(f::ChebFun3, @nospecialize(op), pref, dom, vectorize)
    f = copy(f)
    pref = copy(pref)
    vec_ = vectorize ? 1 : 0
    # Set preferences:
    tech = pref.tech
    prefStruct = pref.cheb3Prefs
    tpref = techPref(tech)
    grid = Int(tpref.minSamples)
    maxRestarts = 10                       # max restarts after the sample test
    pseudoLevel = prefStruct.chebfun3eps
    passSampleTest = prefStruct.sampleTest
    isTrig = tech === TrigTech

    # Initialize:
    n = [grid, grid, grid]                 # coarseResolution
    m = copy(n)                            # fineResolution
    r = [6, 6, 6]                          # rank
    absTol = pseudoLevel
    reffun(nn) = floor(Int, mpower(sqrt(2), floor(2 * log2(nn)) + 1)) + 1
    restarts = 0
    f.domain = dom

    # (the local variables shared with the refinement phase)
    I = Int[]; J = Int[]; K = Int[]
    I2 = Int[]; J2 = Int[]; K2 = Int[]
    JT1 = Int[]; KT1 = Int[]; KT2 = Int[]; IT2 = Int[]; IT3 = Int[]; JT3 = Int[]
    Uc = zeros(0, 0); Vc = zeros(0, 0); Wc = zeros(0, 0)
    relTol = pseudoLevel

    # Main Loop
    happy = false
    while !happy

            # Phase 1
        happyPhase1 = false
        ff = nothing
        while !happyPhase1
            J = _chebfun3f_initializeIndexRandomly(r[2], n[2], restarts)
            K = _chebfun3f_initializeIndexRandomly(r[3], n[3], restarts)

            # Handle to evaluate tensor entries of T_c
            ff = _chebfun3f_makeff(op, dom, isTrig, n)

            for iterations in 1:2
                happyPhase1 = true

                # ACA 1
                T1 = _chebfun3f_evalTensor(collect(1:n[1]), J, K, ff, vec_)

                # Does the function blow up or evaluate to NaN?:
                if !isempty(T1) && isinf(mmaximum(vec(abs.(T1))))
                    cheb_error("CHEBFUN:CHEBFUN3:chebfun3f:inf",
                               "Function returned INF when evaluated")
                elseif any(isnan, T1)
                    cheb_error("CHEBFUN:CHEBFUN3:chebfun3f:nan",
                               "Function returned NaN when evaluated")
                end

                T1 = reshape(T1, n[1], r[2] * r[3])
                _, absTol = _chebfun3f_getTol(T1, pseudoLevel, absTol, dom[2] - dom[1], isTrig)
                Uc, _, _, I, I2 = _chebfun3f_ACA(T1, absTol, n[1])
                r[1] = length(I)
                JT1 = J
                KT1 = K

                # ACA 2
                T2 = _chebfun3f_evalTensor(I, collect(1:n[2]), K, ff, vec_)
                T2 = reshape(permutedims(T2, (2, 1, 3)), n[2], r[1] * r[3])
                _, absTol = _chebfun3f_getTol(T2, pseudoLevel, absTol, dom[4] - dom[3], isTrig)
                Vc, _, _, J, J2 = _chebfun3f_ACA(T2, absTol, n[2])
                r[2] = length(J)
                KT2 = K
                IT2 = I

                # ACA 3
                T3 = _chebfun3f_evalTensor(I, J, collect(1:n[3]), ff, vec_)
                T3 = reshape(permutedims(T3, (3, 1, 2)), n[3], r[1] * r[2])
                relTol, absTol = _chebfun3f_getTol(T3, pseudoLevel, absTol, dom[6] - dom[5], isTrig)
                Wc, _, _, K, K2 = _chebfun3f_ACA(T3, absTol, n[3])
                r[3] = length(K)
                IT3 = I
                JT3 = J

                # Refine n
                breakFlag = false
                while r[1] * 2 * sqrt(2) > n[1]
                    n[1] = reffun(n[1])
                    breakFlag = true
                end
                while r[2] * 2 * sqrt(2) > n[2]
                    n[2] = reffun(n[2])
                    for i in 1:3
                        while r[i] * 2 * sqrt(2) > n[i]
                            n[i] = reffun(n[i])
                        end
                    end
                    breakFlag = true
                end
                while r[3] * 2 * sqrt(2) > n[3]
                    n[3] = reffun(n[3])
                    breakFlag = true
                end

                # Reinitialize after refinement
                if breakFlag
                    happyPhase1 = false
                    break
                    # Proceed to refinement if r < 2
                elseif minimum(r) < 2
                    break
                end
            end
        end

        # Catch the rank zero function:
        if isempty(I) || isempty(J) || isempty(K)
            f.cols = chebfun(zeros(n[1], 1), [dom[1], dom[2]], pref)
            f.rows = chebfun(zeros(n[2], 1), [dom[3], dom[4]], pref)
            f.tubes = chebfun(zeros(n[3], 1), [dom[5], dom[6]], pref)
            f.core = 0
        else
            # Refine
            pref.chebfuneps = relTol
            m = copy(n)

            # Check if further refinement is necessary
            Uf = Uc
            Vf = Vc
            Wf = Wc
            resolvedU, resolvedV, resolvedW = _chebfun3f_happinessCheck3(Uf, Vf, Wf, dom, pref, tech)

            refine(mm) = isTrig ? 2 * mm : 2 * mm - 1
            resolvedU || (m[1] = refine(m[1]))
            resolvedV || (m[2] = refine(m[2]))
            resolvedW || (m[3] = refine(m[3]))

            # Add function evaluations and check again
            while !resolvedU || !resolvedV || !resolvedW
                # function handle to evaluate T_f
                ff = _chebfun3f_makeff(op, dom, isTrig, m)

                # Map the indices from T_c to T_f
                if isTrig
                    refFactor = div.(m, n)
                else
                    refFactor = [0, 0, 0]
                    iter = 0
                    while minimum(refFactor) == 0
                        iter = iter + 1
                        for d in 1:3
                            if n[d] * iter - (iter - 1) == m[d]
                                refFactor[d] = iter
                            end
                        end
                    end
                end
                ref(i, rr) = rr .* i .- (rr - 1)

                # U
                Jr = ref(JT1, refFactor[2])
                Kr = ref(KT1, refFactor[3])
                if !resolvedU
                    Uold = Uf
                    Ij, Ik = _c3ind2sub2((length(Jr), length(Kr)), I2)
                    if vec_ == 0
                        nn = (div(m[1], 2), length(I2))
                        X = repeat(collect(2:2:m[1]), 1, nn[2])
                        Y = repeat(reshape(Jr[Ij], 1, :), nn[1], 1)
                        Z = repeat(reshape(Kr[Ik], 1, :), nn[1], 1)
                        newVals = ff(X, Y, Z)
                        Uf = _c3interleave(newVals, Uold, m[1], nn[2])
                    else
                        Uf = _c3loopfill(m[1], length(I2), Uold,
                                         (i, j) -> ff(i, Jr[Ij[j]], Kr[Ik[j]]))
                    end
                    resolvedU, _, _ = _chebfun3f_happinessCheck3(Uf, nothing, nothing, dom, pref, tech)
                    resolvedU || (m[1] = refine(m[1]))
                end

                # V
                Ir = ref(IT2, refFactor[1])
                Kr = ref(KT2, refFactor[3])
                if !resolvedV
                    Vold = Vf
                    Ji, Jk = _c3ind2sub2((length(Ir), length(Kr)), J2)
                    if vec_ == 0
                        nn = (div(m[2], 2), length(J2))
                        Y = repeat(collect(2:2:m[2]), 1, nn[2])
                        X = repeat(reshape(Ir[Ji], 1, :), nn[1], 1)
                        Z = repeat(reshape(Kr[Jk], 1, :), nn[1], 1)
                        newVals = ff(X, Y, Z)
                        Vf = _c3interleave(newVals, Vold, m[2], nn[2])
                    else
                        Vf = _c3loopfill(m[2], length(J2), Vold,
                                         (i, j) -> ff(Ir[Ji[j]], i, Kr[Jk[j]]))
                    end
                    _, resolvedV, _ = _chebfun3f_happinessCheck3(nothing, Vf, nothing, dom, pref, tech)
                    resolvedV || (m[2] = refine(m[2]))
                end

                # W
                Ir = ref(IT3, refFactor[1])
                Jr = ref(JT3, refFactor[2])
                if !resolvedW
                    Wold = Wf
                    Ki, Kj = _c3ind2sub2((length(Ir), length(Jr)), K2)
                    if vec_ == 0
                        nn = (div(m[3], 2), length(K2))
                        Z = repeat(collect(2:2:m[3]), 1, nn[2])
                        X = repeat(reshape(Ir[Ki], 1, :), nn[1], 1)
                        Y = repeat(reshape(Jr[Kj], 1, :), nn[1], 1)
                        newVals = ff(X, Y, Z)
                        Wf = _c3interleave(newVals, Wold, m[3], nn[2])
                    else
                        Wf = _c3loopfill(m[3], length(K2), Wold,
                                         (i, j) -> ff(Ir[Ki[j]], Jr[Kj[j]], i))
                    end
                    _, _, resolvedW = _chebfun3f_happinessCheck3(nothing, nothing, Wf, dom, pref, tech)
                    resolvedW || (m[3] = refine(m[3]))
                end
            end

            _, absTol = _chebfun3f_getTol(Uf, pseudoLevel, absTol, dom[2] - dom[1], isTrig)
            _, absTol = _chebfun3f_getTol(Vf, pseudoLevel, absTol, dom[4] - dom[3], isTrig)
            _, absTol = _chebfun3f_getTol(Wf, pseudoLevel, absTol, dom[6] - dom[5], isTrig)

            # Phase 3

            # Compute factor matrices
            QU = _c3thinQ(Uf)
            I, QUI = _chebfun3f_DEIM(QU)
            QV = _c3thinQ(Vf)
            J, QVJ = _chebfun3f_DEIM(QV)
            QW = _c3thinQ(Wf)
            K, QWK = _chebfun3f_DEIM(QW)

            # Scaling to ensure the factor matrices contain decaying coefficients
            tmpCore = _chebfun3f_invtprod(_chebfun3f_evalTensor(I, J, K, ff, vec_), QUI, QVJ, QWK)
            colScaling = vec(maximum(abs.(tmpCore); dims = (2, 3)))
            rowScaling = vec(maximum(abs.(tmpCore); dims = (1, 3)))
            tubeScaling = vec(maximum(abs.(tmpCore); dims = (1, 2)))

            # Store chebfun3 object
            f.cols = simplify(chebfun(QU * Diagonal(colScaling), [dom[1], dom[2]], pref))
            f.rows = simplify(chebfun(QV * Diagonal(rowScaling), [dom[3], dom[4]], pref))
            f.tubes = simplify(chebfun(QW * Diagonal(tubeScaling), [dom[5], dom[6]], pref))
            f.cols = simplify(f.cols, pref.chebfuneps, "globaltol")
            f.rows = simplify(f.rows, pref.chebfuneps, "globaltol")
            f.tubes = simplify(f.tubes, pref.chebfuneps, "globaltol")
            f.core = _chebfun3f_invtprod(tmpCore, diagm(colScaling), diagm(rowScaling),
                                         diagm(tubeScaling))
        end

        # Sample test
        if passSampleTest && restarts <= maxRestarts
            # Wrap the op with evaluate in case the 'vectorize' flag is on:
            opS = op
            sampleOP = VecOp((x, y, z) -> _chebfun3_evaluate(opS, x, y, z, vec_))
            happy = _chebfun3_sampleTest(f, sampleOP, absTol, vec_)
        else
            happy = true
        end

        # Restart
        if !happy
            if restarts + 1 == maxRestarts
                cheb_warn("CHEBFUN:CHEBFUN3:chebfun3f:maxRestarts",
                          "chebfun3f: max number of restarts reached")
                return f
            end

            # Increase n
            n[1] = floor(Int, mpower(sqrt(2), floor(2 * log2(n[1])) + 1)) + 1
            n[2] = floor(Int, mpower(sqrt(2), floor(2 * log2(n[2])) + 1)) + 1
            n[3] = floor(Int, mpower(sqrt(2), floor(2 * log2(n[3])) + 1)) + 1
            restarts = restarts + 1

            # Ensure r is large enough for (1,r,r) functions
            if r[1] > 1 || r[2] > 1 || r[2] > 1
                if r[1] < 3
                    r[3] = max(6, 2 * r[3])
                    r[2] = max(6, 2 * r[2])
                elseif r[2] < 2
                    r[1] = max(6, 2 * r[1])
                    r[3] = max(6, 2 * r[3])
                elseif r[3] < 2
                    r[1] = max(6, 2 * r[1])
                    r[2] = max(6, 2 * r[2])
                end
            end

            # Ensure r is large enough very low-rank functions
            r[1] = max(r[1], 3)
            r[2] = max(r[2], 3)
            r[3] = max(r[3], 3)
        end
    end
    return f
end

# The handle `ff(i, j, k)` of chebfun3f.m: evaluate OP at the grid points with
# indices (i, j, k) (arrays of indices allowed) of the n(1) x n(2) x n(3)
# Chebyshev (or equispaced, for trigtech) grid.  (MATLAB captures `n` by
# value, hence the copies.)
Base.@nospecializeinfer function _chebfun3f_makeff(@nospecialize(op), dom, isTrig::Bool, nvec)
    n1, n2, n3 = Int(nvec[1]), Int(nvec[2]), Int(nvec[3])
    if isTrig
        chebX = (i, nn) -> dom[1] + (i - 1) / (nn) * (dom[2] - dom[1])
        chebY = (i, nn) -> dom[3] + (i - 1) / (nn) * (dom[4] - dom[3])
        chebZ = (i, nn) -> dom[5] + (i - 1) / (nn) * (dom[6] - dom[5])
    else
        chebX = (i, nn) -> dom[1] + ((-cos((i - 1) * pi / (nn - 1))) + 1) * (dom[2] - dom[1]) / 2
        chebY = (i, nn) -> dom[3] + ((-cos((i - 1) * pi / (nn - 1))) + 1) * (dom[4] - dom[3]) / 2
        chebZ = (i, nn) -> dom[5] + ((-cos((i - 1) * pi / (nn - 1))) + 1) * (dom[6] - dom[5]) / 2
    end
    return (i, j, k) -> _c3evalop(op, chebX.(i, n1), chebY.(j, n2), chebZ.(k, n3))
end

# Evaluate the tensor ff at indices specified by I, J, K.
function _chebfun3f_evalTensor(I, J, K, ff, vectorize)
    if vectorize == 0     # we can use the efficient evaluations
        nI, nJ, nK = length(I), length(J), length(K)
        X = [I[i] for i in 1:nI, j in 1:nJ, k in 1:nK]
        Y = [J[j] for i in 1:nI, j in 1:nJ, k in 1:nK]
        Z = [K[k] for i in 1:nI, j in 1:nJ, k in 1:nK]
        if length(X) > 0
            return _c3as3(ff(X, Y, Z))
        else
            return zeros(nI, nJ, nK)
        end
    else                  # we need for loops as f is not vectorizable
        return [ff(I[i], J[j], K[k]) for i in eachindex(I), j in eachindex(J), k in eachindex(K)]
    end
end

# Adaptive Cross Approximation with full pivoting.
function _chebfun3f_ACA(A, tol, maxIter)
    rowInd = Int[]
    colInd = Int[]
    Aoriginal = A
    for iter in 1:maxIter
        err, I2 = isempty(A) ? (nothing, 0) : mfindmax(vec(abs.(A)))
        if err === nothing || err < tol
            Ac = Aoriginal[:, colInd]
            Ar = transpose(Aoriginal[rowInd, :])
            At = Aoriginal[rowInd, colInd]
            return Ac, At, Ar, rowInd, colInd
        end
        I, J = chebfun3_myind2sub(size(A), I2)
        push!(rowInd, I)
        push!(colInd, J)
        A = A .- A[:, J:J] * A[I:I, :] ./ A[I, J]
    end
    Ac = Aoriginal[:, colInd]
    Ar = transpose(Aoriginal[rowInd, :])
    At = Aoriginal[rowInd, colInd]
    return Ac, At, Ar, rowInd, colInd
end

# Discrete Empirical Interpolation.
function _chebfun3f_DEIM(U)
    indices = Int[]
    _, I = mfindmax(abs.(U[:, 1]))
    push!(indices, I)
    for l in 2:size(U, 2)
        c = U[indices, 1:(l-1)] \ U[indices, l]
        r = U[:, l] - U[:, 1:(l-1)] * c
        _, I = mfindmax(abs.(r))
        push!(indices, I)
    end
    UI = U[indices, :]
    return indices, UI
end

function _chebfun3f_happinessCheck3(U, V, W, dom, pref, tech)
    resolvedU = true; resolvedV = true; resolvedW = true
    # Happiness-check
    if U !== nothing && length(U) > 0
        resolvedU = _chebfun3_fiberHappy(U, mmaximum(abs.(U[:, 1])), norm(dom[5:6], Inf), pref, tech)
    end
    if V !== nothing && length(V) > 0
        resolvedV = _chebfun3_fiberHappy(V, mmaximum(abs.(V[:, 1])), norm(dom[1:2], Inf), pref, tech)
    end
    if W !== nothing && length(W) > 0
        resolvedW = _chebfun3_fiberHappy(W, mmaximum(abs.(W[:, 1])), norm(dom[3:4], Inf), pref, tech)
    end
    return resolvedU, resolvedV, resolvedW
end

# tech.make(U, data); coeffs = sum(abs(coeffs), 2); happinessCheck(...).
function _chebfun3_fiberHappy(U, vscl, hscl, pref, tech)
    data = MStruct(hscale = hscl, vscale = vscl)
    UT = make(tech, floatmat(U), data)
    UT = copy(UT)
    UT.coeffs = sum(abs.(UT.coeffs); dims = 2)
    ishappy, _ = happinessCheck(UT, nothing, UT.coeffs, nothing, pref)
    return ishappy
end

# Get suitable tolerances as in Chebfun3 (see
# https://github.com/chebfun/chebfun/issues/1491)
function _chebfun3f_getTol(M, pseudoLevel, tolOld, domDiff, isTrig::Bool)
    nr = size(M, 1)
    relTol = 2 * mpower(Float64(nr), 4 / 5) * pseudoLevel
    vscale = isempty(M) ? 0.0 : mmaximum(vec(abs.(M)))
    if isTrig
        cheb = (i, nn) -> -1 + (i - 1) / (nn) * 2
    else
        cheb = (i, nn) -> -cos((i - 1) * pi / (nn - 1))
    end
    points = [cheb(i, nr) for i in 1:nr]
    gradNorms = zeros(max(nr, size(M, 2)))
    dp = diff(points)
    for i in 1:size(M, 2)
        g = abs.(diff(M[:, i]) ./ dp)
        gradNorms[i] = isempty(g) ? 0.0 : mmaximum(g)
    end
    gradNormsMax = isempty(gradNorms) ? 0.0 : mmaximum(gradNorms)
    absTol = max(max(domDiff * gradNormsMax), vscale) * relTol
    absTol = mmaximum([absTol, tolOld, pseudoLevel])
    return relTol, absTol
end

# Random initialization of indices by drawing one index in each of r
# subintervals of equal length (MATLAB rng(16051821+restarts, 'twister')).
function _chebfun3f_initializeIndexRandomly(r, maxVal, restarts)
    box = div(maxVal, r)
    X = Int[]
    g = _C3MT19937(16051821 + restarts)
    for i in 1:r
        val = i * box + _c3mt_randi!(g, box)
        push!(X, val)
    end
    return X
end

# Evaluate X times_1 inv(U) times_2 inv(V) times_3 inv(W) using backslash.
function _chebfun3f_invtprod(X, U, V, W)
    X = _c3as3(X)
    n = (size(X, 1), size(X, 2), size(X, 3))
    m = (size(U, 1), size(V, 1), size(W, 1))
    X = reshape(U \ reshape(X, n[1], n[2] * n[3]), m[1], n[2], n[3])
    X = permutedims(reshape(V \ reshape(permutedims(X, (2, 1, 3)), n[2], m[1] * n[3]),
                            m[2], m[1], n[3]), (2, 1, 3))
    X = permutedims(reshape(W \ reshape(permutedims(X, (3, 2, 1)), n[3], m[2] * m[1]),
                            m[3], m[2], m[1]), (3, 2, 1))
    return X
end

# [i, j] = ind2sub(sz, idx) for a vector of linear indices.
function _c3ind2sub2(sz, idx)
    ci = CartesianIndices((sz[1], sz[2]))
    return [ci[k][1] for k in idx], [ci[k][2] for k in idx]
end

# Uf(2:2:m, 1:nn) = newVals; Uf(1:2:m, 1:nn) = Uold.
function _c3interleave(newVals, Uold, m, nn)
    T = promote_type(eltype(newVals), eltype(Uold), Float64)
    Uf = zeros(T, m, max(nn, size(Uold, 2)))
    Uf[2:2:m, 1:nn] = newVals
    Uf[1:2:m, 1:nn] = Uold[:, 1:nn]
    return Uf
end

# The vectorize == 1 loops of chebfun3f.m.
function _c3loopfill(m, nc, Uold, fun)
    vals = Matrix{Any}(undef, m, nc)
    for i in 1:m, j in 1:nc
        vals[i, j] = mod(i, 2) == 0 ? fun(i, j) : Uold[div(i + 1, 2), j]
    end
    return floatmat(vals)
end

# Q factor of an economy-size QR factorization ([Q, ~] = qr(A, 0)).
_c3thinQ(A) = Matrix(qr(A).Q)

# ========================================================== chebfun3double ===
# Port of @chebfun3/chebfun3double.m: constructor for a discrete tensor of
# values.  This algorithm is equivalent to chebfun3classic for double inputs.
function _chebfun3_chebfun3double(f::ChebFun3, op, dom, pref, isEqui)
    pref = copy(pref)
    pseudoLevel = pref.cheb3Prefs.chebfun3eps
    tech = pref.tech

    f = ChebFun3()
    if !isEqui && length(op) == 1
        c = op isa Number ? op : first(op)
        return _chebfun3_constructor(f, VecOp((x, y, z) -> c .+ 0 .* x), dom)
    end
    op = _c3as3(floatmat_any(op))

    if !isEqui
        m, n, p = size(op)
        out = tensorGrid(tech, [m, n, p], dom)
        xx = out[1]; yy = out[2]; zz = out[3]
    else
        # Equispaced points from ndgrid, not meshgrid!
        x = linspace(dom[1], dom[2], size(op, 1))
        y = linspace(dom[3], dom[4], size(op, 2))
        z = linspace(dom[5], dom[6], size(op, 3))
        xx, yy, zz = _c3ndgrid(x, y, z)
    end

    # Calculate a tolerance and find numerical rank to this tolerance.
    relTol, absTol = _chebfun3_getTol3D(xx, yy, zz, op, maximum(size(op)), dom, pseudoLevel)
    pref.chebfuneps = relTol

    # Perform 3D ACA with complete pivoting:
    factor = 0
    colsValues, rowsValues, pivotVals2D, _, tubesValues, pivotVals3D, _, _, _ =
        _chebfun3_completeACA3D(op, absTol, factor, dom, pref)

    sepRank = length(pivotVals3D)          # first separation rank
    diagValues2D = Vector{Any}(undef, sepRank)
    for k in 1:sepRank
        diagValues2D[k] = diagm(1 ./ _c3vec(pivotVals2D[k]))
    end

    # BTD ---> Tucker compression:
    core, colsValues, rowsValues = _chebfun3_btd2tucker(colsValues, rowsValues,
                                                        diagValues2D, pivotVals3D, absTol)

    # Construct a CHEBFUN3 object.
    if !isEqui
        f.cols = chebfun(colsValues, dom[1:2], pref)
        f.rows = chebfun(rowsValues, dom[3:4], pref)
        f.tubes = chebfun(tubesValues, dom[5:6], pref)
    else
        f.cols = chebfun(colsValues, dom[1:2], "equi", pref)
        f.rows = chebfun(rowsValues, dom[3:4], "equi", pref)
        f.tubes = chebfun(tubesValues, dom[5:6], "equi", pref)
    end
    f.core = core
    f.domain = dom
    return f
end

floatmat_any(x::Number) = _tofloat(x)
floatmat_any(x::AbstractArray) = _tofloatarr(x)
_c3vec(x::Number) = [x]
_c3vec(x::AbstractArray) = vec(x)

# ----------------------------------------- shared helpers (double/classic) --
function _chebfun3_getTol3D(xx, yy, zz, vals, grid, dom, pseudoLevel)
    relTol = 2 * mpower(Float64(grid), 4 / 5) * pseudoLevel   # vscale and hscale invariant
    vscale = mmaximum(vec(abs.(vals)))
    m, n, p = size(_c3as3(vals))
    vals = _c3as3(vals); xx = _c3as3(xx); yy = _c3as3(yy); zz = _c3as3(zz)
    if m >= 2 && n >= 2 && p >= 2
        # Remove some edge values so that df_dx, df_dy and df_dz have the same size.
        df_dx = diff(vals[:, 1:n-1, 1:p-1]; dims = 1) ./ diff(xx[:, 1:n-1, 1:p-1]; dims = 1)
        df_dy = diff(vals[1:m-1, :, 1:p-1]; dims = 2) ./ diff(yy[1:m-1, :, 1:p-1]; dims = 2)
        df_dz = diff(vals[1:m-1, 1:n-1, :]; dims = 3) ./ diff(zz[1:m-1, 1:n-1, :]; dims = 3)
        gradNorms = [mmaximum(vec(abs.(df_dx))), mmaximum(vec(abs.(df_dy))),
                     mmaximum(vec(abs.(df_dz)))]
    else
        # This happens if the input in not a trivariate function in which case
        # we basically disable using gradient information:
        gradNorms = [1.0]
    end
    domDiff = [dom[2] - dom[1], dom[4] - dom[3], dom[6] - dom[5]]
    absTol = max(mmaximum(gradNorms .* domDiff), vscale) * relTol
    return relTol, absTol
end

# Non-adaptive (fixed-size) MACA, i.e., a 3D analogue of Gaussian elimination
# with complete pivoting (subfunction completeACA3D).
function _chebfun3_completeACA3D(A, tol, factor, dom, pref)
    pseudoLevel = pref.cheb3Prefs.chebfun3eps
    tech = pref.tech
    A = _c3as3(A)
    T = eltype(A)

    # Set up output variables.
    n1, n2, n3 = size(A)
    width = min(n3, n1 * n2)       # Use to tell us how many pivots we can take
    pivotValues3D = T[0]           # Store an unknown number of Pivot values
    pivotIndices3D = zeros(Int, 1, 3)  # Store (col, row, tube) of pivot locations
    ifail3D = true                 # Assume we fail in 3D ACA
    ifail2D = true                 # Assume we also fail in the 2D ACAs
    globalTol = nothing

    # Main algorithm
    iter = 0                       # Count number of interpolated rows/slices.
    infNorm, ind = mfindmax(vec(abs.(A)))   # Complete pivoting
    col, row, tube = _c3ind2sub3(size(A), ind)

    scl = infNorm
    # If the function is the zero function.
    if scl == 0
        pivotValues3D = T[0]
        fibers = zeros(T, 1, 1)
        colsBtd = Any[0.0]
        rowsBtd = Any[0.0]
        pivotValues2D = Any[0.0]
        pivotIndices2D = Any[zeros(Int, 1, 2)]
        ifail3D = false
        ifail2D = false
    else
        fibers = zeros(T, n3, 1)
        colsBtd = Any[zeros(n1, 1)]
        rowsBtd = Any[zeros(n2, 1)]
        pivotValues2D = Any[0.0]
        pivotIndices2D = Any[zeros(Int, 1, 2)]
    end
    dom2D = dom[1:4]

    while (infNorm > tol) && (iter < width / factor) && (iter < width)
        fiber = A[col, row, :]              # Extract skeleton tubes.
        slice = A[:, :, tube]               # Extract skeleton slices.
        PivVal3D = A[col, row, tube]        # = f(X(col), Y(row), Z(tube)) at first.

        # Use the first slice to compute globalTol for 2D ACAs applied to all
        # slices.
        if iter == 0
            out = tensorGrid(tech, [n1, n2], dom2D)
            globalTol = _chebfun3_GetTol2D(out[1], out[2], slice, dom2D, pseudoLevel)
        end

        # Apply 2D ACA to each slice to form columns and rows in block term
        # decomposition:
        c2, pv2, r2, pi2, ifail2DIter = _chebfun3_chebfun2ACA(slice, globalTol, factor)
        # It is the 1st slice which shows whether or not we got the 2D rank right.
        if iter == 0
            ifail2D = ifail2DIter
        end

        # Update the tensor, i.e., compute the residual tensor:
        Slice = (_c3mat(c2) * diagm(1 ./ _c3vec(pv2))) * transpose(_c3mat(r2))
        A = A .- chebfun3_outerProd(Slice, fiber ./ PivVal3D)

        # Keep track of progress in 3D ACA:
        iter = iter + 1
        fibers = _c3setcols(fibers, iter:iter, reshape(fiber, :, 1))
        _c3setat!(colsBtd, iter, c2)
        _c3setat!(rowsBtd, iter, r2)
        _c3setat!(pivotValues2D, iter, pv2)
        _c3setat!(pivotIndices2D, iter, pi2)
        pivotValues3D = _c3setat(pivotValues3D, iter, PivVal3D)
        if iter > size(pivotIndices3D, 1)
            pivotIndices3D = vcat(pivotIndices3D, [col row tube])
        else
            pivotIndices3D[iter, :] = [col, row, tube]
        end

        # Find next 3D pivot value and its location:
        infNorm, ind = mfindmax(vec(abs.(A)))
        col, row, tube = _c3ind2sub3(size(A), ind)
    end

    if iter > 0 && all(_c3vec(pivotValues2D[iter]) .== 0)
        # If the last 2D pivot was zero, remove it
        colsBtd = colsBtd[1:iter-1]
        rowsBtd = rowsBtd[1:iter-1]
        pivotValues2D = pivotValues2D[1:iter-1]
        pivotIndices2D = pivotIndices2D[1:iter-1]
        fibers = fibers[:, 1:iter-1]
        pivotValues3D = pivotValues3D[1:iter-1]
        pivotIndices3D = pivotIndices3D[1:iter-1, :]
        # If the last 2D pivot was zero, infNorm will be NaN: put it 0 to get
        # ifail3D = 0.
        infNorm = 0.0
    end

    if infNorm <= tol
        ifail3D = false                 # We didn't fail in 3D ACA.
        if iter == 0
            ifail2D = false
        end
    end
    if iter > width / factor
        ifail3D = true                  # We did fail in 3D ACA.
    end

    return colsBtd, rowsBtd, pivotValues2D, pivotIndices2D, fibers, pivotValues3D,
           pivotIndices3D, ifail3D, ifail2D
end

# v{k} = x for a growing cell array / vector.
function _c3setat!(v::Vector{Any}, k, x)
    k <= length(v) ? (v[k] = x) : push!(v, x)
    return v
end
function _c3setat(v::AbstractVector, k, x)
    T = promote_type(eltype(v), typeof(x))
    w = Vector{T}(v)
    k <= length(w) ? (w[k] = x) : push!(w, x)
    return w
end

_c3mat(x::Number) = fill(x, 1, 1)
_c3mat(x::AbstractVector) = reshape(x, :, 1)
_c3mat(x::AbstractMatrix) = x

# GETTOL2D   Calculate a tolerance for the Chebfun2 constructor.
function _chebfun3_GetTol2D(xx, yy, vals, dom, pseudoLevel)
    m, n = size(vals, 1), size(vals, 2)
    grid = max(m, n)
    relTol = mpower(Float64(grid), 4 / 5) * pseudoLevel
    if m >= 2 && n >= 2
        dfdx = diff(vals[:, 1:n-1]; dims = 1) ./ diff(xx[:, 1:n-1]; dims = 1)
        dfdy = diff(vals[1:m-1, :]; dims = 2) ./ diff(yy[1:m-1, :]; dims = 2)
        gradNorms = [mmaximum(vec(abs.(dfdx))), mmaximum(vec(abs.(dfdy)))]
    else
        gradNorms = [1.0]
    end
    vscale = mmaximum(vec(abs.(vals)))
    domDiff = [dom[2] - dom[1], dom[4] - dom[3]]
    absTol = max(mmaximum(gradNorms .* domDiff), vscale) * relTol
    return absTol
end

function _chebfun3_chebfun2ACA(op, tol, factor)
    if factor != 0
        factor = 2
    end
    pivotVals, pivotLoc, row, col, ifail2D = _chebfun3_completeACA2D(op, tol, factor)
    return col, pivotVals, row, pivotLoc, ifail2D
end

# 2D ACA with complete pivoting (continuous analogue of Gaussian elimination
# with complete pivoting).  Returns (pivotValue, pivotElement, rows, cols,
# ifail2D) as the MATLAB subfunction completeACA2D.
function _chebfun3_completeACA2D(A, tol, factor)
    nx, ny = size(A)
    width = min(nx, ny)           # Use to tell us how many pivots we can take.
    T = eltype(A)
    pivotValue = T[0]             # Store an unknown number of Pivot values.
    pivotElement = zeros(Int, 1, 2)   # Store (j,k) entries of pivot location.
    ifail2D = true                # Assume we fail.

    # Main algorithm
    zRows = 0                     # count number of zero cols/rows.
    infNorm, ind = mfindmax(vec(abs.(A)))
    row, col = chebfun3_myind2sub(size(A), ind)

    # Bias toward diagonal for square matrices (see reasoning below):
    if nx == ny && (mmaximum(abs.(diag(A))) - infNorm) > -tol
        infNorm, ind = mfindmax(abs.(diag(A)))
        row = ind
        col = ind
    end

    scl = infNorm
    # If the function is the zero function
    if scl == 0
        # (cols = 0, rows = 0, the loop below is not entered)
        return 0.0, pivotElement, 0.0, 0.0, false
    end
    cols = zeros(T, nx, 1)
    rows = zeros(T, 1, ny)

    while (infNorm > tol) && (zRows < width / factor) && (zRows < min(nx, ny))
        c = A[:, col]                  # Extract skeleton columns
        rr = A[row, :]                 # Extract skeleton rows
        PivVal = A[row, col]
        cols = _c3setcols(cols, zRows+1:zRows+1, reshape(c, :, 1))
        if zRows + 1 > size(rows, 1)
            rows = vcat(rows, reshape(rr, 1, :))
        else
            rows[zRows+1, :] = rr
        end
        A = A .- c * transpose(rr ./ PivVal)     # One step of GE

        # Keep track of progress.
        zRows = zRows + 1
        pivotValue = _c3setat(pivotValue, zRows, PivVal)
        if zRows > size(pivotElement, 1)
            pivotElement = vcat(pivotElement, [row col])
        else
            pivotElement[zRows, :] = [row, col]
        end

        # Find value and index of next 2D pivot
        infNorm, ind = mfindmax(vec(abs.(A)))
        row, col = chebfun3_myind2sub(size(A), ind)

        # Have a bias towards the diagonal of A.
        if nx == ny && (mmaximum(abs.(diag(A))) - infNorm) > -tol
            infNorm, ind = mfindmax(abs.(diag(A)))
            row = ind
            col = ind
        end
    end

    if infNorm <= tol
        ifail2D = false               # We didn't fail in 2D ACA
    end
    if zRows >= (width / factor)
        ifail2D = true                # We did fail in 2D ACA
    end

    # Store skeleton rows also as column vectors.
    return pivotValue, pivotElement, Matrix(transpose(rows)), cols, ifail2D
end

function _chebfun3_btd2tucker(colsValues, rowsValues, diagValues2D, pivotVals3D, absTol)
    nn = length(pivotVals3D)
    sizeIndex = zeros(Int, nn)
    allColsL = Any[]; allRowsL = Any[]
    allDiags = Float64[]
    for kkk in 1:nn
        rv = _c3mat(rowsValues[kkk])
        sizeIndex[kkk] = size(rv, 2)
        push!(allColsL, _c3mat(colsValues[kkk]))
        push!(allRowsL, rv)
        allDiags = vcat(allDiags, _c3vec(diag(_c3mat(diagValues2D[kkk]))))
    end
    allCols = reduce(hcat, allColsL)
    allRows = reduce(hcat, allRowsL)
    sizeIndex = cumsum([0; sizeIndex])

    # Compress allCols and allRows:
    if size(allCols, 2) > 1
        Su, _, Vu, colsTucker = _chebfun3_completeACA2D(allCols, absTol, 0)
        Vu = _c3mat(Vu) * diagm(1 ./ _c3vec(Su))
    else
        colsTucker = allCols
        Vu = fill(1.0, 1, 1)
    end

    if size(allRows, 2) > 1
        Sv, _, Vv, rowsTucker = _chebfun3_completeACA2D(allRows, absTol, 0)
        Vv = _c3mat(Vv) * diagm(1 ./ _c3vec(Sv))
    else
        rowsTucker = allRows
        Vv = fill(1.0, 1, 1)
    end
    colsTucker = _c3mat(colsTucker)
    rowsTucker = _c3mat(rowsTucker)

    # Form the core tensor:
    T = promote_type(eltype(Vu), eltype(Vv), eltype(allDiags), eltype(pivotVals3D))
    core = zeros(T, size(colsTucker, 2), size(rowsTucker, 2), nn)
    for kkk in 1:nn
        idx = sizeIndex[kkk]+1:sizeIndex[kkk+1]
        core[:, :, kkk] = transpose(Vu[idx, :]) * diagm(allDiags[idx]) * Vv[idx, :] ./ pivotVals3D[kkk]
    end

    if mmaximum(vec(abs.(allCols))) == 0 || mmaximum(vec(abs.(allRows))) == 0
        # zero input
        core = 0.0
    end
    return core, colsTucker, rowsTucker
end

# ========================================================== chebfun3classic ==
# Port of @chebfun3/chebfun3classic.m: the legacy slice-Tucker constructor of
# Hashemi and Trefethen (SISC 39 (2017)).
Base.@nospecializeinfer function _chebfun3_chebfun3classic(f::ChebFun3, @nospecialize(op), pref, dom, vectorize, fiberDim)
    f = copy(f)
    pref = copy(pref)
    dom = copy(dom)
    vec_ = vectorize ? 1 : 0
    # Set preferences:
    tech = pref.tech
    tpref = techPref(tech)
    grid = Int(tpref.minSamples)
    maxSample = tpref.maxLength            # This is the maxSample used in Phase II.
    maxSamplePhase1 = 363
    prefStruct = pref.cheb3Prefs
    maxRank = prefStruct.maxRank
    pseudoLevel = prefStruct.chebfun3eps
    passSampleTest = prefStruct.sampleTest

    # Dimension clustering
    if fiberDim === nothing || (fiberDim isa AbstractArray && isempty(fiberDim))
        fiberDim = _chebfun3_dimCluster(op, dom, vec_, pref)
    end
    fiberDim = Int(fiberDim isa AbstractArray ? first(fiberDim) : fiberDim)
    if fiberDim == 1
        op0 = op
        op = _c3permop(op0, (y, z, x) -> (x, y, z))
        dom = [dom[3], dom[4], dom[5], dom[6], dom[1], dom[2]]
    elseif fiberDim == 2
        op0 = op
        op = _c3permop(op0, (z, x, y) -> (x, y, z))
        dom = [dom[5], dom[6], dom[1], dom[2], dom[3], dom[4]]
    end
    isHappy = false     # We are currently unresolved.
    failure = false     # Reached max discretization size without being happy.

    while !isHappy && !failure
        # Main loop of the constructor
        out = tensorGrid(tech, [grid, grid, grid], dom)
        xx = out[1]; yy = out[2]; zz = out[3]
        grid2D = grid
        vals = _c3as3(_chebfun3_evaluate(op, xx, yy, zz, vec_))

        # Does the function blow up or evaluate to NaN?:
        vscale = mmaximum(vec(abs.(vals)))
        if isinf(vscale)
            cheb_error("CHEBFUN:CHEBFUN3:constructor:inf", "Function returned INF when evaluated")
        elseif any(isnan, vals)
            cheb_error("CHEBFUN:CHEBFUN3:constructor:nan", "Function returned NaN when evaluated")
        end

        factor = 2 * sqrt(2)  # Ratio between width of tensor and rank.
        relTol, absTol = _chebfun3_getTol3D(xx, yy, zz, vals, grid, dom, pseudoLevel)
        pref.chebfuneps = relTol

        # PHASE 1: Apply 3D ACA to tensor of values
        colsValues, rowsValues, pivotVals2D, pivotIndices2D, fibersValues, pivotVals3D,
            pivotIndices3D, iFail3D, iFail2D = _chebfun3_completeACA3D(vals, absTol, factor, dom, pref)

        while (iFail3D || iFail2D) && grid < maxSamplePhase1
            # Refine sampling on tensor grid:
            if iFail3D
                grid = _chebfun3_gridRefinePhase1(grid, pref)
                out = tensorGrid(tech, [grid, grid, grid], dom)
            elseif iFail2D
                grid2D = _chebfun3_gridRefinePhase1(grid2D, pref)
                out = tensorGrid(tech, [grid2D, grid2D, grid], dom)
            end
            xx = out[1]; yy = out[2]; zz = out[3]

            vals = _c3as3(_chebfun3_evaluate(op, xx, yy, zz, vec_))   # Resample
            relTol, absTol = _chebfun3_getTol3D(xx, yy, zz, vals, grid, dom, pseudoLevel)
            pref.chebfuneps = relTol

            colsValues, rowsValues, pivotVals2D, pivotIndices2D, fibersValues, pivotVals3D,
                pivotIndices3D, iFail3D, iFail2D = _chebfun3_completeACA3D(vals, absTol, factor, dom, pref)
        end

        # If the rank of the function is above maxRank then stop.
        if length(pivotVals3D) > maxRank
            cheb_warn("CHEBFUN:CHEBFUN3:constructor:rank", "Not a low-rank function.")
            failure = true
        end

        # Check if the pivot rows, columns and tubs are resolved.
        resolvedTubs, resolvedCols, resolvedRows =
            _chebfun3_happinessCheckBTD(fibersValues, colsValues, rowsValues, dom, pref, tech)
        isHappy = resolvedCols && resolvedRows && resolvedTubs

        # Prepare for Phase 2:
        gridX, gridY, gridZ = size(vals)
        sepRank = length(pivotVals3D)   # first separation rank

        colsValues = Any[_c3mat(c) for c in colsValues]
        rowsValues = Any[_c3mat(c) for c in rowsValues]
        fibersValues = _c3mat(fibersValues)
        diagValues2D = Any[]
        pivPos3D = zeros(0, 3)
        pivPos2D = Any[]
        PI3D = pivotIndices3D
        PI2D = Any[]

        # Check whether the function is zero:
        if length(pivotVals3D) == 1 && pivotVals3D[1] == 0
            isHappy = true
        else
            # Find the location of 3D and 2D pivot values:
            pivPos3D = hcat(xx[pivotIndices3D[:, 1], 1, 1], yy[1, pivotIndices3D[:, 2], 1],
                            zz[1, 1, pivotIndices3D[:, 3]])
            PI3D = copy(pivotIndices3D)
            for k in 1:sepRank
                push!(pivPos2D, hcat(xx[pivotIndices2D[k][:, 1], 1, 1],
                                     yy[1, pivotIndices2D[k][:, 2], 1]))
            end
            PI2D = Any[copy(p) for p in pivotIndices2D]
            diagValues2D = Any[diagm(1 ./ _c3vec(pivotVals2D[k])) for k in 1:sepRank]
        end

        # PHASE 2:
        grid_Phase1 = grid
        failure = false
        m = gridX; n = gridY; p = gridZ
        while !isHappy && !failure
            m = gridX
            n = gridY
            p = gridZ
            # Identify direction/directions that need refinement:
            if !resolvedTubs
                # Double sampling along skeleton tubes
                p, nesting = _chebfun3_gridRefinePhase2(p, pref)
                Z = tensorGrid(tech, [p], dom[5:6])
                fibersValues = _c3fiberValues(op, pivPos3D, Z, sepRank, vec_)
                # Find location of pivots on new grid (using nesting property).
                PI3D[:, 3] = nesting[PI3D[:, 3]]
            else
                Z = tensorGrid(tech, [p], dom[5:6])
                fibersValues = _c3fiberValues(op, pivPos3D, Z, sepRank, vec_)
            end

            if !resolvedCols && resolvedRows
                # Double sampling along the column slices only, i.e., in x.
                m, nesting = _chebfun3_gridRefinePhase2(m, pref)
                X = tensorGrid(tech, [m], dom[1:2])
                Y = tensorGrid(tech, [n], dom[3:4])
                colsValues, rowsValues = _c3sliceValues(op, X, Y, pivPos2D, pivPos3D, sepRank, vec_)
                PI3D[:, 1] = nesting[PI3D[:, 1]]
                for k in 1:sepRank
                    PI2D[k][:, 1] = nesting[PI2D[k][:, 1]]
                end
            elseif resolvedCols && !resolvedRows
                n, nesting = _chebfun3_gridRefinePhase2(n, pref)
                X = tensorGrid(tech, [m], dom[1:2])
                Y = tensorGrid(tech, [n], dom[3:4])
                colsValues, rowsValues = _c3sliceValues(op, X, Y, pivPos2D, pivPos3D, sepRank, vec_)
                PI3D[:, 2] = nesting[PI3D[:, 2]]
                for k in 1:sepRank
                    PI2D[k][:, 2] = nesting[PI2D[k][:, 2]]
                end
            elseif !resolvedCols && !resolvedRows
                m, nesting1 = _chebfun3_gridRefinePhase2(m, pref)
                n, nesting2 = _chebfun3_gridRefinePhase2(n, pref)
                X = tensorGrid(tech, [m], dom[1:2])
                Y = tensorGrid(tech, [n], dom[3:4])
                colsValues, rowsValues = _c3sliceValues(op, X, Y, pivPos2D, pivPos3D, sepRank, vec_)
                PI3D[:, 1] = nesting1[PI3D[:, 1]]
                PI3D[:, 2] = nesting2[PI3D[:, 2]]
                for k in 1:sepRank
                    PI2D[k][:, 1] = nesting1[PI2D[k][:, 1]]
                    PI2D[k][:, 2] = nesting2[PI2D[k][:, 2]]
                end
            end

            # Now, apply ACA to the skeletons only.
            for kk in 1:sepRank
                jj = kk
                nn2D = length(_c3vec(pivotVals2D[jj]))
                if !resolvedCols || !resolvedRows
                    for iii in 1:nn2D-1
                        cv = colsValues[jj]; rv = rowsValues[jj]
                        idxr = PI2D[jj][iii+1:nn2D, 2]
                        cv2 = cv[:, iii+1:end] .- (cv[:, iii] .* diagValues2D[jj][iii, iii]) *
                                                  transpose(rv[idxr, iii])
                        cv = _c3setcols(cv, iii+1:size(cv, 2), cv2)
                        idxc = PI2D[jj][iii+1:nn2D, 1]
                        rv2 = rv[:, iii+1:end] .- transpose((cv[idxc, iii] .* diagValues2D[jj][iii, iii]) *
                                                            transpose(rv[:, iii]))
                        rv = _c3setcols(rv, iii+1:size(rv, 2), rv2)
                        colsValues[jj] = cv; rowsValues[jj] = rv
                    end
                end

                # Apply 3D ACA just on the the skeleton columns, rows and tubes.
                if !resolvedCols || !resolvedRows
                    # Step 1: update colsValues
                    for ii in kk+1:sepRank
                        colsValues[ii] = colsValues[ii] .- ((colsValues[kk] * diagValues2D[kk]) *
                            transpose(rowsValues[kk][PI2D[ii][:, 2], :])) .*
                            (fibersValues[PI3D[ii, 3], kk] ./ pivotVals3D[kk])
                    end
                    # Step 2: update rowsValues
                    for ii in kk+1:sepRank
                        rowsValues[ii] = rowsValues[ii] .- transpose(colsValues[kk][PI2D[ii][:, 1], :] *
                            diagValues2D[kk] * transpose(rowsValues[kk])) .*
                            (fibersValues[PI3D[ii, 3], kk] ./ pivotVals3D[kk])
                    end
                end

                # Step 3: update fibersValues
                for ii in kk+1:sepRank
                    s = (colsValues[kk][PI3D[ii, 1]:PI3D[ii, 1], :] * diagValues2D[kk] *
                         transpose(rowsValues[kk][PI3D[ii, 2]:PI3D[ii, 2], :]))[1, 1]
                    newcol = fibersValues[:, ii] .- s .* (fibersValues[:, kk] ./ pivotVals3D[kk])
                    fibersValues = _c3setcols(fibersValues, ii:ii, reshape(newcol, :, 1))
                end
            end

            # 3D HAPPINESSCHECK again only on non-happy fibers:
            colsHscale = norm(dom[1:2], Inf)
            colsVscale = mmaximum(vec(abs.(colsValues[1])))
            if !resolvedCols
                resolvedCols = _chebfun3_fiberHappy(colsValues[1], colsVscale, colsHscale, pref, tech)
            end
            rowsHscale = norm(dom[3:4], Inf)
            rowsVscale = mmaximum(vec(abs.(rowsValues[1])))
            if !resolvedRows
                resolvedRows = _chebfun3_fiberHappy(rowsValues[1], rowsVscale, rowsHscale, pref, tech)
            end
            tubesHscale = norm(dom[5:6], Inf)
            tubesVscale = mmaximum(vec(abs.(fibersValues)))
            if !resolvedTubs
                resolvedTubs = _chebfun3_fiberHappy(fibersValues, tubesVscale, tubesHscale, pref, tech)
            end
            isHappy = resolvedCols && resolvedRows && resolvedTubs

            gridX = !resolvedCols ? _chebfun3_gridRefinePhase2(gridX, pref)[1] : m
            gridY = !resolvedRows ? _chebfun3_gridRefinePhase2(gridY, pref)[1] : n
            gridZ = !resolvedTubs ? _chebfun3_gridRefinePhase2(gridZ, pref)[1] : p

            # STOP if degree is over maxLength:
            if max(gridX, gridY, gridZ) >= maxSample
                cheb_warn("CHEBFUN:CHEBFUN3:constructor:notResolved",
                          "Unresolved with maximum CHEBFUN3 length: $(maxSample).")
                failure = true
            end
            grid = min(m, n, p)
        end
        # End of Phase II
        # If f is numerically zero, artificially set the columns, rows and
        # fibers to zero.
        if mnorm(colsValues[1]) == 0 || mnorm(rowsValues[1]) == 0 || mnorm(fibersValues) == 0
            fibersValues = zeros(grid, 1)
            colsValues = Any[zeros(grid, 1)]
            rowsValues = Any[zeros(grid, 1)]
            diagValues2D = Any[fill(0.0, 1, 1)]
            pivotVals3D = [Inf]
            isHappy = true
        end

        # PHASE 3: BTD2Tucker compression.
        core = nothing
        if isHappy || failure
            core, colsValues, rowsValues = _chebfun3_btd2tucker(colsValues, rowsValues,
                                                                diagValues2D, pivotVals3D, absTol)
        end

        # Construct a CHEBFUN3 object, simplify skeletons and call a sampleTest.
        f.cols = chebfun(_c3mat(colsValues), dom[1:2], pref)
        f.rows = chebfun(_c3mat(rowsValues), dom[3:4], pref)
        f.tubes = chebfun(_c3mat(fibersValues), dom[5:6], pref)
        f.cols = simplify(f.cols, pref.chebfuneps, "globaltol")
        f.rows = simplify(f.rows, pref.chebfuneps, "globaltol")
        f.tubes = simplify(f.tubes, pref.chebfuneps, "globaltol")
        f.core = core
        f.domain = dom

        # Sample Test
        if passSampleTest
            opS = op
            sampleOP = VecOp((x, y, z) -> _chebfun3_evaluate(opS, x, y, z, vec_))
            pass = _chebfun3_sampleTest(f, sampleOP, absTol, vec_)
            if !pass
                isHappy = false
            end
        end

        if !isHappy
            grid = _chebfun3_gridRefinePhase1(grid_Phase1, pref)
        end
    end

    # Permute back the object if necessary:
    if fiberDim == 1
        f = permute(f, [3, 1, 2])
    elseif fiberDim == 2
        f = permute(f, [2, 3, 1])
    end
    return f
end

# op permuted: `newop(a, b, c) = op(perm(a, b, c)...)`, keeping vectorisation.
function _c3permop(op, perm)
    if op isa VecOp
        return VecOp((a, b, c) -> _c3evalop(op, perm(a, b, c)...))
    elseif op isa Number
        return op
    end
    return (a, b, c) -> op(perm(a, b, c)...)
end

# A(:, cols) = B (A grown/promoted as needed).
function _c3setcols(A, cols, B)
    T = promote_type(eltype(A), eltype(B))
    nc = max(size(A, 2), maximum(cols; init = 0))
    A2 = zeros(T, size(A, 1), nc)
    A2[:, 1:size(A, 2)] = A
    A2[:, cols] = B
    return A2
end

# fibersValues(:, k) = squeeze(evaluate(op, ndgrid(pivPos3D(k,1), pivPos3D(k,2), Z)))
Base.@nospecializeinfer function _c3fiberValues(@nospecialize(op), pivPos3D, Z, sepRank, vec_)
    cols = Any[]
    for k in 1:sepRank
        xx, yy, zz = _c3ndgrid([pivPos3D[k, 1]], [pivPos3D[k, 2]], Z)
        push!(cols, vec(_chebfun3_evaluate(op, xx, yy, zz, vec_)))
    end
    return floatmat(reduce(hcat, cols))
end

Base.@nospecializeinfer function _c3sliceValues(@nospecialize(op), X, Y, pivPos2D, pivPos3D, sepRank, vec_)
    colsValues = Any[]
    for k in 1:sepRank
        xx, yy, zz = _c3ndgrid(X, pivPos2D[k][:, 2], [pivPos3D[k, 3]])
        push!(colsValues, floatmat(_c3squeeze2(_chebfun3_evaluate(op, xx, yy, zz, vec_))))
    end
    rowsValues = Any[]
    for k in 1:sepRank
        xx, yy, zz = _c3ndgrid(pivPos2D[k][:, 1], Y, [pivPos3D[k, 3]])
        push!(rowsValues, floatmat(permutedims(_c3squeeze2(_chebfun3_evaluate(op, xx, yy, zz, vec_)))))
    end
    return colsValues, rowsValues
end
# An n1 x n2 x 1 array as a matrix.
_c3squeeze2(A::AbstractArray) = reshape(A, size(A, 1), size(A, 2))
_c3squeeze2(A::Number) = fill(A, 1, 1)

# Grid refinement strategy in Phase 1: It increases sampling by a factor of
# sqrt(2) on tensor grid for all TECHS.
function _chebfun3_gridRefinePhase1(grid, pref)
    tech = pref.tech
    if tech === ChebTech2 || tech === ChebTech1
        grid = floor(Int, mpower(sqrt(2), floor(2 * log2(grid)) + 1)) + 1
    elseif tech === TrigTech
        grid = Int(mround((floor(mpower(sqrt(2), floor(2 * log2(grid)) + 1)) + 1) / 2) * 2)
    else
        cheb_error("CHEBFUN:CHEBFUN3:constructor:gridRefinePhase1:techType",
                   "Technology is unrecognized.")
    end
    return grid
end

# Grid refinement strategy for tech in Phase 2
function _chebfun3_gridRefinePhase2(grid, pref)
    tech = pref.tech
    if tech === ChebTech2
        grid = 2 * grid - 1
        nesting = collect(1:2:grid)
    elseif tech === TrigTech
        grid = 2 * grid
        nesting = collect(1:2:grid)
    elseif tech === ChebTech1
        grid = 3 * grid
        nesting = collect(2:3:grid)
    else
        cheb_error("CHEBFUN:CHEBFUN3:constructor:gridRefinePhase2:techType",
                   "Technology is unrecognized.")
    end
    return grid, nesting
end

# Choose the right dimension for clustering in Phase 1.
Base.@nospecializeinfer function _chebfun3_dimCluster(@nospecialize(op), dom, vectorize, pref)
    grid = 10
    tech = pref.tech
    out = tensorGrid(tech, [grid, grid, grid], dom)
    vals = _c3as3(_chebfun3_evaluate(op, out[1], out[2], out[3], vectorize))

    # Using SVD and 1D Chebfun:
    F1 = unfold(ChebFun3, vals, 1)
    F2 = unfold(ChebFun3, vals, 2)
    F3 = unfold(ChebFun3, vals, 3)
    rX = _c3mrank(permutedims(F1))
    rY = _c3mrank(permutedims(F2))
    rZ = _c3mrank(permutedims(F3))
    r = [rX, rY, rZ]
    ind = findall(r .== minimum(r))
    if length(ind) == 1
        return ind[1]
    end
    # More than one minimum ranks exist:
    tol = 1e-3
    lenX = length(simplify(chebfun(F1[:, 1]), tol))
    lenY = length(simplify(chebfun(F2[:, 1]), tol))
    lenZ = length(simplify(chebfun(F3[:, 1]), tol))
    len = [lenX, lenY, lenZ]
    if length(ind) == 2
        index = argmax([len[ind[1]], len[ind[2]]])
        return ind[index]
    else
        return argmax(len)
    end
end

# MATLAB rank of a matrix: number of singular values > max(size(A))*eps(norm(A)).
function _c3mrank(A)
    isempty(A) && return 0
    s = svdvals(A)
    tol = maximum(size(A)) * eps(s[1])
    return count(>(tol), s)
end

# Happiness-check for the BTD: It uses all the fibers and columns and rows in
# the first term of the BTD.
function _chebfun3_happinessCheckBTD(fibersValues, colsValues, rowsValues, dom, pref, tech)
    fibersValues = _c3mat(fibersValues)
    c1 = _c3mat(colsValues[1]); r1 = _c3mat(rowsValues[1])
    vsclFib = mmaximum(abs.(fibersValues[:, 1]))
    vsclSli = mmaximum(vec(abs.(c1)))
    vsclSli = max(vsclSli, mmaximum(vec(abs.(r1))))
    resolvedFibers = _chebfun3_fiberHappy(fibersValues, vsclFib, norm(dom[5:6], Inf), pref, tech)
    resolvedSlice1 = _chebfun3_fiberHappy(c1, vsclSli, norm(dom[1:2], Inf), pref, tech)
    resolvedSlice2 = _chebfun3_fiberHappy(r1, vsclSli, norm(dom[3:4], Inf), pref, tech)
    return resolvedFibers, resolvedSlice1, resolvedSlice2
end

# ============================================================= sampleTest ====
# Port of @chebfun3/private/sampleTest.m: test an evaluation of input OP
# against a CHEBFUN3 at Halton points.
Base.@nospecializeinfer function _chebfun3_sampleTest(f::ChebFun3, @nospecialize(sampleOP), tol, flag = 0)
    domain = f.domain
    if flag == 0
        n = 30
        xeval, yeval, zeval = _chebfun3_halton(n, domain)
        # Evaluate the op:
        vOp = _c3evalop(sampleOP, xeval, yeval, zeval)
    else
        # sample on less points if the op is unvectorized.
        n = 20
        xeval, yeval, zeval = _chebfun3_halton(n, domain)
        xeval, yeval, zeval = _c3ndgrid(xeval, yeval, zeval)
        vOp = [_c3evalop(sampleOP, xeval[i], yeval[i], zeval[i]) for i in CartesianIndices(xeval)]
    end

    # Evaluate the CHEBFUN3 object:
    vFun = feval(f, xeval, yeval, zeval)

    # If the evaluation differs from the op evaluation, SAMPLETEST failed:
    # MATLAB: if ( any(max(abs(vOp - vFun)) > 10*tol) ) pass = false.
    d = abs.(vOp .- vFun)
    if ndims(d) <= 1 || _c3ndims(d) <= 2 && (size(d, 1) == 1 || size(d, 2) == 1)
        return !(mmaximum(vec(d)) > 10 * tol)
    end
    # 3D case: max along dim 1 (1 x n2 x n3), any along dim 2 (1 x 1 x n3),
    # and `if` of an array is true iff all its entries are nonzero.
    d3 = _c3as3(d)
    M = [mmaximum(d3[:, j, k]) for j in 1:size(d3, 2), k in 1:size(d3, 3)]
    anyk = [any(M[:, k] .> 10 * tol) for k in 1:size(M, 2)]
    return !all(anyk)
end

# Halton sequences (deterministic low discrepancy points), scaled to the
# domain of the chebfun3.
function _chebfun3_halton(numpts, domain)
    ndims_ = 3
    p = [2, 3, 5, 7, 11, 13]
    H = zeros(numpts, ndims_)
    for k in 1:ndims_
        N = p[k]
        v1 = [0.0]
        v2 = collect(0.0:N-1)
        lv1 = 1
        while lv1 <= numpts
            v2 = v2[1:max(2, min(N, ceil(Int, (numpts + 1) / lv1)))] ./ N
            v1 = vec([v2[j] + v1[i] for i in eachindex(v1), j in eachindex(v2)])
            lv1 = length(v1)
        end
        H[:, k] = v1[2:numpts+1]
    end
    x = (domain[2] - domain[1]) .* H[:, 1] .+ domain[1]
    y = (domain[4] - domain[3]) .* H[:, 2] .+ domain[3]
    z = (domain[6] - domain[5]) .* H[:, 3] .+ domain[5]
    return x, y, z
end

# Port of @chebfun3/private/singleSignTest.m: heuristic check for sign change.
# Returns (ss, wzero, ispos).
function _chebfun3_singleSignTest(F::ChebFun3)
    tol = 2 * chebfun3eps()
    ss = false
    ispos = false
    X = vec(sample(F))
    vs = vscale(F)
    if all(X .> -tol * vs)          # If all values are nonnegative
        ss = true
        ispos = true
    elseif all(X .< tol * vs)       # If all values are not positive
        ss = true
    end
    wzero = any(X .== 0)            # Any exact zeros on the grid?
    return ss, wzero, ispos
end
