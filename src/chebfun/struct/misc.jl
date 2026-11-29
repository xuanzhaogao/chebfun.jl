# Miscellaneous @chebfun methods: jump, removeDeltas, dirac, logical, deriv,
# why, chebtune.

"""
    jump(f, x, c=0)

Port of @chebfun/jump.m: the jump in the CHEBFUN `f` over the point `x`,
`f(x, "right") - f(x, "left") - c`.

Example: `x = chebfun(identity); jump(sign(x), 0)` returns 2.
"""
function jump(f::AbstractChebfun, x, c = 0)
    # JUMP() is just a wrapper for FEVAL() and MINUS():
    return feval(f, x, "right") .- feval(f, x, "left") .- c
end

"""
    removeDeltas(F)

Port of @chebfun/removeDeltas.m: a CHEBFUN identical to `F` with all delta
functions removed.
"""
function removeDeltas(F::ChebFun)
    F = copy(F)
    F.funs = Fun[removeDeltas(g) for g in F.funs]
    # (MATLAB: chebfun.getValuesAtBreakpoints(F.funs); the breakpoints are not
    # used when no op is given.)
    F.pointValues = chebfun_getValuesAtBreakpoints(F.funs, F.domain)
    return F
end

"""
    d = dirac(f)
    d = dirac(f, n)

Port of @chebfun/dirac.m: a CHEBFUN `d` which is zero on the domain of the
CHEBFUN `f` except at the simple roots of `f`, where it has delta functions
(of strength `1/|f'(r)|`; half of that at a root at an end point of the
domain).  `dirac(f, n)` is the `n`th derivative of `dirac(f)`.  `dirac(f)` is
not defined if `f` has a zero of order greater than one in its domain.  If
`f` has breakpoints, they should not coincide with the roots of `f`.
"""
function dirac(f::AbstractChebfun, varargin...)
    # Empty argument:
    if isempty(f)
        return f
    end
    # Deal with quasimatrices:
    if numColumns(f) > 1
        C = cheb2cell(f)
        d = [dirac(C[k], varargin...) for k in eachindex(C)]
        return hcat(d...)
    end
    f = f::ChebFun
    # Handle the case for derivatives of delta function:
    if length(varargin) > 0
        if length(varargin) > 1
            cheb_error("CHEBFUN:CHEBFUN:dirac:dirac", "Too many input arguments.")
        end
        # Order of the derivative of dirac delta function:
        n = varargin[1]
        if !(n isa Real) || n < 0 || mround(n) != n
            cheb_error("CHEBFUN:CHEBFUN:dirac:dirac",
                       "Order of the derivative must be be a non-negative integer.")
        end
        if n == 0  # Trivial case
            return dirac(f)
        else
            return diff(dirac(f), Int(n))
        end
    end

    # Set a tolerance and get the domain of f:
    tol = eps()
    dom = f.domain
    a = dom[1]
    b = dom[end]
    vscl = vscale(f)
    # Extract the 'normal' roots of f:
    r = roots(f, "nojump", "nozerofun")
    r = msort(vec(collect(r)))
    rootA = false
    rootB = false
    # Check roots at the end points of f:
    if isempty(r)
        # If there are no roots, still check roots at the end points:
        if abs(feval(f, a, "right")) < 100 * tol * vscl
            rootA = true
            r = [r; a]
        end
        if abs(feval(f, b, "left")) < 100 * tol * vscl
            rootB = true
            r = [r; b]
        end
    else
        # If there are roots, check if they are at the end points:
        if r[1] > a
            rootA = false
        elseif abs(feval(f, a, "right")) < 100 * tol * vscl
            rootA = true
            if r[1] != a
                r = [a; r]
            end
        end
        if r[end] < b
            rootB = false
        elseif abs(feval(f, b, "left")) < 100 * tol * vscl
            rootB = true
            if r[end] != b
                r = [r; b]
            end
        end
    end

    # Initialize a zero CHEBFUN:
    d = chebfun(0, [a, b])
    # If there is no root of F within the domain or at the end points, return
    # with a zero CHEBFUN:
    if isempty(r)
        return d
    end

    # Check if any of the roots is not simple by looking at the derivative:
    fp = diff(f)
    fpVals = feval(fp, r)
    if any(abs.(fpVals) .< 100 * tol * vscale(fp))
        cheb_error("CHEBFUN:CHEBFUN:dirac:dirac", "Function has a root which is not simple")
    end
    # Place deltas with appropriate scaling at interior roots.
    deltaMag = 1 ./ abs.(vec(collect(fpVals)))

    # Use half of the strength if there is a root at the end point of the
    # domain of the input CHEBFUN and update the pointValues:
    pointValues = [0.0; 0.0]
    if rootA
        deltaMag[1] = deltaMag[1] / 2
        pointValues[1] = sign(deltaMag[1]) * Inf
    end
    if rootB
        deltaMag[end] = deltaMag[end] / 2
        pointValues[2] = sign(deltaMag[end]) * Inf
    end

    # Call the DELTAFUN constructor directly:
    data = MStruct(deltaMag = permutedims(deltaMag), deltaLoc = permutedims(r))
    d = copy(d)
    funs = copy(d.funs)
    funs[1] = deltafun(d.funs[1], data)
    d.funs = funs
    d.pointValues = pointValues
    return d
end

"""
    logical(f)

Port of @chebfun/logical.m: the CHEBFUN which is one where `f` is nonzero and
zero elsewhere.  Breakpoints are added at the roots of `f`.
"""
function logical(f::ChebFun)
    # Add breaks at the roots (since these will take the value 0 in the output).
    f = copy(addBreaksAtRoots(f))
    # Loop over the FUNs:
    f.funs = Fun[logical(g) for g in f.funs]
    # pointValues:
    tol = vscale(f) * eps()
    f.pointValues = abs.(f.pointValues) .> tol
    return f
end

"""
    deriv(f, x)
    deriv(f, x, m)
    deriv(f, x, s)
    deriv(f, x, s, m)

Port of @chebfun/deriv.m: evaluate the (`m`th, default first) derivative of
the CHEBFUN `f` at the points `x`, i.e., `feval(diff(f, m), x)`.  `s` is one
of "left", "right", "-", "+" for one-sided limits (see `feval`).

Examples:

    u = chebfun(sin); deriv(u, 1)             # u'(1)
    deriv(u, 0.5, 2)                          # u''(0.5)
    x = chebfun(identity); u = abs(x)
    deriv(u, 0, "left"), deriv(u, 0, "right") # -1, 1
"""
function deriv(f::AbstractChebfun, xx, varargin...)
    # The most trivial case:
    if isempty(f)
        return Float64[]
    end
    # By default, compute first derivative:
    m = 1
    args = collect(Any, varargin)
    # Parse the inputs:
    if length(args) == 1
        if args[1] isa Number             # DERIV(F, X, M)
            m = args[1]
            args = Any[]
        else                              # DERIV(F, X, S)
            m = 1
        end
    elseif length(args) == 2              # DERIV(F, X, S, M)
        m = args[2]
        args = Any[args[1]]
    end
    if m == 0
        # Trivial case
        return feval(f, xx, args...)
    end
    return feval(diff(f, Int(m)), xx, args...)
end

"""
    why(f)
    why(f, n)
    g = why(f, n; nargout=1)

Port of @chebfun/why.m: a succinct answer to almost any Chebfun-related
question in the many languages of the friends of Chebfun.  `why(f)` prints a
random answer, `why(f, n)` the `n`th answer.  With `nargout=1` the answer is
returned as `scribble(s)` instead of being printed.
"""
function why(f::AbstractChebfun, r = nothing; nargout::Int = 0)
    n = 12  # Number of Chebfun languages
    if r === nothing
        r = ceil(Int, n * rand())
    end
    s = if r == 1
        # English (or American-English!):
        # Nick Trefethen, Toby Driscoll, Nick Hale,
        # Sheehan Olver, Mark Richardson, Zachary Battles
        # Alex Townsend, James Lottes, Matthew Green
        "Because Nick said so!"
    elseif r == 2
        # Spanish: Ricardo Pachon
        "!Porque Nick lo dice!"
    elseif r == 3
        # Portuguese: Rodrigo Platte
        "Porque o Nick disse!"
    elseif r == 4
        # Icelandic: Asgeir Birkisson
        "Því Nick mælti svo!"
    elseif r == 5
        # Afrikaans: Andre Weideman
        "Omdat Nick so sê!"
    elseif r == 6
        # Dutch: Joris Van Deun
        "Omdat Nick het zegt!"
    elseif r == 7
        # Swiss German: Pedro Gonnet
        "Wills dr Nick gseit hett!"
    elseif r == 8
        # French: Cecile Piret
        "Parce-que Nick le dit !"
    elseif r == 9
        # Urdu: Mohsin Javed
        "Kiyon ke Nick ne kaha tha!"
    elseif r == 10
        # Luxembourgish: Georges Klein
        "Well den Nick et gesot huet!"
    elseif r == 11
        # German: Stefan Guettel
        "Weil es Nick so gesagt hat!"
    elseif r == 12
        # Chinese: Kuan Xu
        "因为尼克是这么说的！"
    else
        "Good question!"
    end
    if nargout < 1
        println(s)
        return nothing
    end
    return scribble(s)
end

"""
    chebtune(f, d=2)
    s, Fc = chebtune(f, d; nargout=2)

Port of @chebfun/chebtune.m: CHEBFUN melody player.  The real part of the
values of each column of `f` gives the pitch (0 is the tone c'', integers
below and above are semitones); the melodies are separated in the stereo
panorama and last `d` seconds (`d >= 0.5`).

Julia has no built-in audio player, so the sound is not played (MATLAB's
warning `CHEBFUN:CHEBFUN:chebtune:unsupportedPlatform` for platforms without
Java audio is issued); the samples `s` (an n x 2 matrix) and the sampling
rate `Fc` are returned with `nargout >= 1`.

Example (police car):

    x = chebfun(identity)
    s, Fc = chebtune([9 + 6*sin(46*x)  7 + 10*sin(4*x)], 5; nargout=2)
"""
function chebtune(f::AbstractChebfun, d = 2; nargout::Int = 0)
    d = max(d, 0.5)
    Fc = 22050          # Sound sampling rate.
    df = 75             # CHEBFUN sampling divisor.
    dom = _quasimatrix_col(f, 1).domain
    t = linspace(dom[1], dom[end], floor(Int, d * Fc / df))
    s = feval(f, t)                      # Sample
    s = real.(s isa AbstractVector ? reshape(s, :, 1) : s)
    s[(abs.(s) .> 60) .| isnan.(s)] .= -Inf  # Silence
    tone0 = 523.25                       # c''
    s = tone0 .* 2 .^ (s ./ 12)          # Note to frequency.
    s = kron(s, ones(df, 1))             # Upsampling.
    s = 0.5 .* sin.(2 * pi .* cumsum(s; dims = 1) ./ Fc)  # Frequency to waveform.
    ch = size(s, 2)                      # Number of channels.
    # Fade in and out to remove blub:
    fl = 500
    fade = repeat(reshape(linspace(1, 0, fl), :, 1), 1, ch)
    s[1:fl, :] = s[1:fl, :] .* fade[end:-1:1, :]
    s[end+1-fl:end, :] = s[end+1-fl:end, :] .* fade
    s = [s; zeros(5000, ch)]
    if ch > 1
        chv = reshape(linspace(0.1, 0.9, ch), :, 1)
        chv = chv ./ sum(chv)
        s = s * [chv chv[end:-1:1, :]]
    else
        s = [s s]
    end
    # (MATLAB plays the sound with a Java audioplayer when available.)
    cheb_warn("CHEBFUN:CHEBFUN:chebtune:unsupportedPlatform",
              "This platform does not support specifying FS or BITS when not using Java.")
    if nargout > 1
        return s, Fc
    elseif nargout > 0
        return s
    end
    return nothing
end
