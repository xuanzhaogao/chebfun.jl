# Ports of the top-level plotting functions scribble.m, scribble2.m,
# cheblogo.m, cheb2logo.m, phaseplot.m, chebsnake.m, chebsnake2.m.

"""
    f = scribble(s)   /   scribble(s, dom)

Port of scribble.m: a complex-valued CHEBFUN writing the text `s` (letters in
upper case, numerals, punctuation and some symbols), parameterised on `[-1, 1]`
(or `dom`), with range in the box `[-1, 1] x [0, 1]` of the complex plane.
One linear piece per pen stroke.  Unsupported characters are skipped with the
warning `CHEBFUN:scribble:unknownChar`.

Example: `f = scribble("The quick brown fox"); plot(f)` (with Plots.jl).
"""
function scribble(s::AbstractString, dom = nothing)
    chars = collect(s)
    lengthS = length(chars)
    fData = Any[]
    ns = 0  # Store the total number of strokes.

    # Pen strokes through the complex points v (shifted to character j).
    function c(v, j)
        v = ComplexF64.(collect(v))
        cv = Any[]
        for l in 2:length(v)
            # Shift:
            stroke = (v[l-1:l] .+ (j - 1)) .* 2 ./ lengthS .- 1
            # Grab the x- and y-coordinates:
            sr = real.(stroke)
            si = imag.(stroke)
            # Construct the function handle (capturing the current ns):
            ns0 = ns
            push!(cv, t -> (t - ns0) * (sr[2] - sr[1]) + sr[1] +
                           im * ((t - ns0) * (si[2] - si[1]) + si[1]))
            # Count the total number of the strokes:
            ns = ns + 1
        end
        return cv
    end

    for j in 1:lengthS
        ch = uppercase(chars[j])
        t = if ch == 'A'
            c([0, .4+1im, .8, .6+.5im, .2+.5im], j)
        elseif ch == 'B'
            c([0, 1im, .8+.9im, .8+.6im, .5im, .8+.4im, .8+.1im, 0], j)
        elseif ch == 'C'
            c([.8+1im, .8im, .2im, .8], j)
        elseif ch == 'D'
            c([0, .8+.1im, .8+.9im, 1im, 0], j)
        elseif ch == 'E'
            c([.8+1im, 1im, .5im, .5im+.7, .5im, 0, .8], j)
        elseif ch == 'F'
            c([.8+1im, 1im, .5im, .5im+.7, .5im, 0], j)
        elseif ch == 'G'
            c([.8+1im, .8im, .2im, .6, .6+.5im, .4+.5im, .8+.5im], j)
        elseif ch == 'H'
            c([0, 1im, .5im, .5im+.8, .8+1im, .8], j)
        elseif ch == 'I'
            c([0, .8, .4, .4+1im, 1im, .8+1im], j)
        elseif ch == 'J'
            c([0, .4, .4+1im, 1im, .8+1im], j)
        elseif ch == 'K'
            c([0, 1im, .5im, .8+1im, .5im, .8], j)
        elseif ch == 'L'
            c([1im, 0, .8], j)
        elseif ch == 'M'
            c([0, .1+1im, .4, .7+1im, .8], j)
        elseif ch == 'N'
            c([0, 1im, .8, .8+1im], j)
        elseif ch == 'O'
            c([0, 1im, .8+1im, .8, 0], j)
        elseif ch == 'Q'
            c([0, 1im, .8+1im, .8, .6+.2im, .9-.1im, .8, 0], j)
        elseif ch == 'P'
            c([0, 1im, .8+1im, .8+.5im, .5im], j)
        elseif ch == 'R'
            c([0, 1im, .8+1im, .8+.6im, .5im, .8], j)
        elseif ch == 'S'
            c([.8+1im, .9im, .6im, .8+.4im, .8+.1im, 0], j)
        elseif ch == 'T'
            c([.4, .4+1im, 1im, .8+1im], j)
        elseif ch == 'U'
            c([1im, .1, .7, .8+1im], j)
        elseif ch == 'V'
            c([1im, .4, .8+1im], j)
        elseif ch == 'W'
            c([1im, .2, .4+1im, .6, .8+1im], j)
        elseif ch == 'X'
            c([1im, .8, .4+.5im, .8+1im, 0], j)
        elseif ch == 'Y'
            c([1im, .4+.5im, .8+1im, .4+.5im, .4], j)
        elseif ch == 'Z'
            c([1im, .8+1im, 0, .8], j)
            # Numerals
        elseif ch == '0'
            c([0, 1im, .8+1im, 0, .8, .8+1im], j)
        elseif ch == '1'
            c([0, .8, .4, .4+1im, .1+.8im], j)
        elseif ch == '2'
            c([.8, 0, .5im, .8+.5im, .8+1im, 1im], j)
        elseif ch == '3'
            c([1im, .8+1im, .8+.5im, .1+.5im, .8+.5im, .8, 0], j)
        elseif ch == '4'
            c([1im, .5im, .8+.5im, .8+1im, .8], j)
        elseif ch == '5'
            c([.8+1im, 1im, .5im, .8+.5im, .8, 0], j)
        elseif ch == '6'
            c([.8+1im, 1im, 0, .8, .8+.5im, .5im], j)
        elseif ch == '7'
            c([1im, .8+1im, .2], j)
        elseif ch == '8'
            c([1im, .8+1im, .8, 0, .5im, 1im, .5im, .8+.5im], j)
        elseif ch == '9'
            c([.8, .8+1im, 1im, .5im, .8+.5im], j)
            # Punctuation
        elseif ch == '.'
            c([0, .05, .05+.05im, .05im, 0], j)
        elseif ch == ','
            c([-0.1-.15im, -.05-.15im, .1+.05im, .05+.05im, -.1-.15im], j)
        elseif ch == ';'
            [c([-0.1-.15im, -.05-.15im, .1+.05im, .05+.05im, -.1-.15im] .+ (.375+.3im), j);
             c([.05, .1, .1+.05im, .05+.05im, .05] .+ (.375+.7im), j)]
        elseif ch == ':'
            [c([0, .05, .05+.05im, .05im, 0] .+ (.375+.3im), j);
             c([0, .05, .05+.05im, .05im, 0] .+ (.375+.7im), j)]
        elseif ch == '?'
            [c([.6im, 1im, .8+1im, .8+.5im, .4+.5im, .4+.2im], j);
             c([.35, .45, .45+.05im, .35+.05im, .35], j)]
        elseif ch == '!'
            [c([.4+1im, .4+.2im], j); c([.35, .45, .45+.05im, .35+.05im, .35], j)]
        elseif ch == '\''
            c([.3+.7im, .4+1im], j)
        elseif ch == '"'
            [c([.33+.8im, .33+1im], j); c([.66+.8im, .66+1im], j)]
        elseif ch == '`'
            c([.5+.7im, .4+1im], j)
        elseif ch == '_'
            c([-.1, .9], j)
        elseif ch == ' '
            Any[]  # Space
            # Parentheses
        elseif ch == ')'
            c([.3+1im, .4+.9im, .5+.75im, .5+.25im, .4+.1im, .3], j)
        elseif ch == '('
            c([.5+1im, .4+.9im, .3+.75im, .3+.25im, .4+.1im, .5], j)
        elseif ch == '['
            c([.5, .3, .3+1im, .5+1im], j)
        elseif ch == ']'
            c([.3, .5, .5+1im, .3+1im], j)
        elseif ch == '{'
            c([.5, .4+.1im, .4+.4im, .3+.5im, .4+.6im, .4+.9im, .5+1im], j)
        elseif ch == '}'
            c([.3, .4+.1im, .4+.4im, .5+.5im, .4+.6im, .4+.9im, .3+1im], j)
            # Symbols (math)
        elseif ch == '-'
            c([.1+.5im, .7+.5im], j)
        elseif ch == '+'
            c([.5im, .8+.5im, .4+.5im, .4+.9im, .4+.1im], j)
        elseif ch == '*'
            [c([.4+.7im, .4+.9im], j); c([.32+.73im, .48+.87im], j);
             c([.48+.73im, .32+.87im], j)]
        elseif ch == '/'
            c([.2, .6+1im], j)
        elseif ch == '^'
            c([.2+.7im, .4+1im, .6+.7im], j)
        elseif ch == '='
            [c([.1+.4im, .7+.4im], j); c([.1+.6im, .7+.6im], j)]
        elseif ch == '<'
            c([.6+.3im, .2+.5im, .6+.7im], j)
        elseif ch == '>'
            c([.2+.3im, .6+.5im, .2+.7im], j)
            # Symbols (other)
        elseif ch == '\\'
            c([.6, .2+1im], j)
        elseif ch == '|'
            c([.4, .4+1im], j)
        elseif ch == '%'
            [c([.1, .7+1im], j); c(3 .* [0, .05, .05+.05im, .05im, 0] .+ (.2+.85im), j);
             c(3 .* [0, .05, .05+.05im, .05im, 0] .+ (.5+.05im), j)]
        elseif ch == '#'
            [c([.3+.1im, .3+.9im], j); c([.5+.1im, .5+.9im], j); c([.2+.3im, .6+.3im], j);
             c([.2+.7im, .6+.7im], j)]
        elseif ch == '~'
            c([.2+.45im, .3+.55im, .5+.45im, .6+.55im], j)
        elseif ch == '@'
            c([.8, 0, 1im, .8+1im, .8+.25im, .2+.25im, .2+.75im, .6+.75im, .6+.25im], j)
        elseif ch == '$'
            [c([.8+1im, .9im, .6im, .8+.4im, .8+.1im, 0], j); c([.4, .4+1im], j)]
        elseif ch == '£' || ch == '�'
            c([.8+1im, .3+1im, .2+.5im, .5+.5im, .5im, .2+.5im, .2, 0.1, .8], j)
        elseif ch == '&'
            c([.8, .7im, 1im, .7+1im, .7+.7im, .3im, 0, .4, .8+.27im], j)
        else
            cheb_warn("CHEBFUN:scribble:unknownChar",
                      "\"$(chars[j])\" is not supported by scribble. (But please feel " *
                      "free write it and email it to help@chebfun.org)")
            Any[]
        end
        if !isempty(t)
            append!(fData, t)
        end
    end

    # Construct the CHEBFUN representation of the text:
    f = chebfun(fData, collect(0.0:ns))

    # Rescale the ends to [-1 1] (or a given domain):
    if dom === nothing
        dom = [-1, 1]
    end
    f = newDomain(f, dom)
    return f
end

# --------------------------------------------------------------- scribble2 --

"""
    Str = _scribble2_bitmap(s)

The 0/1 bitmap of the text `s` built by scribble2.m (letters are 9x9 blocks,
each successive character is shifted down by one row), before the CHEBFUN2
construction.
"""
function _scribble2_bitmap(s::AbstractString)
    s = uppercase(s)
    space = zeros(9, 9)

    A = copy(space)
    A[1, [4, 5, 6]] .= 1
    A[2, [3, 4, 5, 6, 7]] .= 1
    A[3, [2, 3, 4, 6, 7, 8]] .= 1
    A[4, [1:3; 7:9]] .= 1
    A[5:end, [1:3; 7:9]] .= 1
    A[[5, 6], :] .= 1

    B = copy(space)
    B[[1, 2, 4, 5, 8, 9], :] .= 1
    B[:, 1:2] .= 1
    B[:, 8:9] .= 1
    B[81] = 0
    B[73] = 0
    B[77] = 0

    C = copy(space)
    C[[1, 9], 4:8] .= 1
    C[[2, 8], [3:5; 7:9]] .= 1
    C[[3, 7], [2:4; 8:9]] .= 1
    C[[4, 5, 6], 1:3] .= 1

    D = copy(space)
    D[:, [1, 2, 8, 9]] .= 1
    D[[1, 2, 8, 9], :] .= 1
    D[[73, 81]] .= 0

    E = copy(space)
    E[:, [1, 2]] .= 1
    E[[1, 2, 4, 5, 6, 8, 9], 2:9] .= 1
    E[4:7, 8:9] .= 0

    F = copy(E)
    F[8:9, 3:9] .= 0
    F[6, 3:9] .= 0
    F[4:5, 7] .= 0

    G = copy(space)
    G[[1, 9], 3:8] .= 1
    G[[2, 8], 2:9] .= 1
    G[[3, 7], [1:3; 7:9]] .= 1
    G[[4, 5, 6], 1:2] .= 1
    G[[5, 6], 6:9] .= 1

    H = copy(space)
    H[:, [1, 2, 8, 9]] .= 1
    H[[4, 5], :] .= 1

    I = copy(space)
    I[:, 4:6] .= 1
    I[[1, 2, 8, 9], 1:9] .= 1

    J = copy(space)
    J[[1, 2], 1:end] .= 1
    J[1:end-2, [4, 5, 6]] .= 1
    J[7, 1:2] .= 1
    J[8, 1:6] .= 1
    J[9, 2:5] .= 1

    K = copy(space)
    K[:, [1, 2]] .= 1
    K[4:6, 3] .= 1
    K[32:10:end] .= 1
    K[33:10:63] .= 1
    K[31:10:end] .= 1
    K[32:8:70] .= 1
    K[31:8:70] .= 1
    K[33:8:end] .= 1

    L = copy(space)
    L[:, [2, 3]] .= 1
    L[[8, 9], 2:9] .= 1

    M = copy(space)
    M[:, [1, 2, 8, 9]] .= 1
    M[20:10:40] .= 1
    M[21:10:41] .= 1
    M[41:8:71] .= 1
    M[40:8:71] .= 1

    N = copy(space)
    N[:, [1, 2, 8, 9]] .= 1
    N[10:10:end] .= 1
    N[11:10:end] .= 1
    N[12:10:end] .= 1

    O = copy(space)
    O[[1, 2, 8, 9], :] .= 1
    O[:, [1, 2, 8, 9]] .= 1
    O[[1, 9, 73, 81]] .= 0

    P = copy(space)
    P[:, [1, 2]] .= 1
    P[[1, 2, 5, 6], :] .= 1
    P[[3, 4], 8:9] .= 1
    P[1, 9] = 0
    P[6, 9] = 0

    Q = copy(O)
    Q[end] = 1
    Q[60:61] .= 1
    Q[51:52] .= 1
    Q[79] = 0
    Q[63] = 0

    R = copy(P)
    R[32:10:end] .= 1
    R[41:10:end] .= 1
    R[23:10:end] .= 1
    R[1, 9] = 0

    S = copy(space)
    S[[1, 2, 4, 5, 8, 9], :] .= 1
    S[1:5, 1:2] .= 1
    S[5:9, 8:9] .= 1
    S[1, 1] = 0
    S[end] = 0
    S[4, 9] = 0
    S[5, 1] = 0

    T = copy(space)
    T[1:2, :] .= 1
    T[:, 4:6] .= 1

    U = copy(O)
    U[1:2, :] .= 0
    U[1:2, [1, 2, 8, 9]] .= 1

    W = copy(space)
    W[1:12:30] .= 1
    W[2:12:30] .= 1
    W[3:12:30] .= 1
    W[11:12:30] .= 1
    W[12:12:30] .= 1
    W[10:12:30] .= 1
    W[8:9, 4] .= 1
    W[7:8, 5] .= 1
    W[7, 4:6] .= 1
    W[6, 5] = 1
    W = Float64.((W .!= 0) .| (fliplr(W) .!= 0))

    V = copy(space)
    V[1:11:50] .= 1
    V[2:11:40] .= 1
    V[3:11:40] .= 1
    V[7:8, 5] .= 1
    V[1:2, 2] .= 1
    V[4, 3] = 1
    V[6, 4] = 1
    V[:, 5:9] = fliplr(V[:, 1:5])

    X = copy(space)
    X[1:10:end] .= 1
    X[2:10:end] .= 1
    X[10:10:end] .= 1
    X = Float64.((X .!= 0) .| (fliplr(X) .!= 0))

    Y = copy(space)
    Y[1:10:40] .= 1
    Y[2:10:40] .= 1
    Y[10:10:40] .= 1
    Y[5:9, 4:5] .= 1
    Y = Float64.((Y .!= 0) .| (fliplr(Y) .!= 0))

    Z = copy(space)
    Z[[1:2; 8:9], :] .= 1
    Z[9:8:end] .= 1
    Z[8:8:end] .= 1
    Z[10:8:end] .= 1

    # Numerals
    zero = copy(O)
    zero[5, 5] = 1

    one = copy(I)
    one[1:2, [1:3; 7:9]] .= 0
    one[2, 3] = 1
    one[3, 2:3] .= 1
    one[4, 1:2] .= 1

    two = copy(space)
    two[1, 2:8] .= 1
    two[2, :] .= 1
    two[3, [1:2; 7:9]] .= 1
    two[4, 6:8] .= 1
    two[5, 5:7] .= 1
    two[6, 4:6] .= 1
    two[7, 3:5] .= 1
    two[8:9, :] .= 1

    three = fliplr(E)
    three[[4, 6], 3:6] .= 0
    three[[1, 5, 9], 9] .= 0
    three[[3, 7], 7] .= 1
    three[5, 2] = 1

    four = copy(space)
    four[:, 6:8] .= 1
    four[6:7, :] .= 1
    four[2, 5] = 1
    four[3, 4:5] .= 1
    four[4, 3:4] .= 1
    four[5, 2:3] .= 1

    five = copy(S)
    five[[1, 5], 1] .= 1
    five[7, 1:2] .= 1
    five[9, 1] = 0

    six = copy(S)
    six[5:8, 1:2] .= 1
    six[9, 1] = 0
    six[1, 9] = 0

    seven = copy(two)
    seven[1, [1, 9]] .= 1
    seven[8, [1; 5:9]] .= 0
    seven[9, 4:9] .= 0

    eight = copy(B)
    eight[[1, 5, 9]] .= 0

    nine = copy(S)
    nine[3:5, 8:9] .= 1
    nine[[1, 9], [1, 9]] .= 0
    nine[7, 1:2] .= 1

    # Punctuation
    exclam = copy(space)
    exclam[[1:6; 8:9], 4:6] .= 1

    letters = Dict('A' => A, 'B' => B, 'C' => C, 'D' => D, 'E' => E, 'F' => F,
                   'G' => G, 'H' => H, 'I' => I, 'J' => J, 'K' => K, 'L' => L,
                   'M' => M, 'N' => N, 'O' => O, 'P' => P, 'Q' => Q, 'R' => R,
                   'S' => S, 'T' => T, 'U' => U, 'V' => V, 'W' => W, 'X' => X,
                   'Y' => Y, 'Z' => Z, ' ' => space, '!' => exclam, '0' => zero,
                   '1' => one, '2' => two, '3' => three, '4' => four, '5' => five,
                   '6' => six, '7' => seven, '8' => eight, '9' => nine)

    # Padding:
    b = zeros(9, 2)
    Str = zeros(9, 50)
    pad = zeros(0, 9)
    for ch in s
        Str = [Str; zeros(1, size(Str, 2))]
        b = [b; 0 0]
        pad = [pad; zeros(1, 9)]
        haskey(letters, ch) || cheb_error("MATLAB:UndefinedFunction",
                                          "Unrecognized function or variable '$ch'.")
        Str = [[Str b] [pad; letters[ch]]]
    end

    # Padding:
    Str = [Str zeros(size(Str, 1), 50)]
    Str = [zeros(20, size(Str, 2)); Str; zeros(20, size(Str, 2))]
    return Str
end

"""
    f = scribble2(s)   /   scribble2(s, rk)   /   frames = scribble2(s; nargout=0)

Port of scribble2.m: a CHEBFUN2 writing the text `s` (letters, numerals,
`' '` and `'!'`), built from a 0/1 bitmap of the text (rank `rk` if given).
With `nargout=0`, the contour plots of the rank-1, 2, ... approximations are
returned as a vector of `ChebAxes` frames.  Requires the chebfun2 component.
"""
function scribble2(s::AbstractString = "HAPPY BIRTHDAY LNT!", rk = nothing; nargout::Int = 1)
    Str = _scribble2_bitmap(s)
    if rk !== nothing
        f = chebfun2(flipud(Str), rk)
    else
        f = chebfun2(flipud(Str))
    end
    nargout == 0 || return f

    x = linspace(-1, 1, 200)
    xx = repeat(reshape(x, 1, :), length(x), 1)
    yy = repeat(x, 1, length(x))
    C, D, R = cdr(f)
    C = feval(C, x)
    R = feval(R, x)
    frames = ChebAxes[]
    r = rank(f)
    for rk in 1:r
        use = rk
        if rk == 11
            use = 10
        end
        if rk == 16
            use = 15
        end
        g = C[:, 1:use] * D[use, use] * R[:, 1:use]'
        ax = ChebAxes()
        _newplot!(ax)
        c = _gobject("contour"; XData = xx, YData = yy, ZData = g,
                     LevelList = collect(0.35:0.05:0.85), LineStyle = "-", LineWidth = 0.5,
                     LineColor = "flat", ZLocation = "zmin", DisplayName = "",
                     Visible = "on", HandleVisibility = "on")
        _addchildren!(ax, [c])
        ax.props.Visible = "off"
        _mtitle!(ax, @sprintf("Rank = %u", rk))
        push!(frames, ax)
    end
    return frames
end

# ---------------------------------------------------------------- cheblogo --

"""
    ax = cheblogo()   /   f = cheblogo(; nargout=1)

Port of cheblogo.m: plot of the Chebfun logo (the Chebyshev polynomial
`T_10` on `[-1, 0.957]` with a shadow and the letters of "chebfun" at
Chebyshev extrema), returned as a `ChebAxes`; with `nargout=1` the CHEBFUN
of the logo is returned instead.
"""
function cheblogo(; nargout::Int = 0)
    # Make a CHEBFUN of the logo:
    f = chebpoly(10)
    dom = [-1, 0.957]
    f = restrict(f, dom)
    x = chebfun(x -> x, dom)

    if nargout > 0
        # Export the logo:
        return f
    end

    ax = ChebAxes()

    # Plot the shadow:
    plot(ax, x + 0.015, f - 0.075, "color", 0.7 .* [1, 1, 1], "LineWidth", 5)
    hold(ax, true)

    # Plot the curve:
    plot(ax, f, "b", "LineWidth", 5)

    # Plot the text:
    t = -cos.(pi .* collect(2:8) ./ 10) .* 0.99    # cheb extrema (tweaked)
    y = 0 .* t
    h = _mtext!(ax, t, y, [string(ch) for ch in "chebfun"], "FontSize", 28,
                "hor", "cen", "vert", "mid")

    # (MATLAB chooses the font Rockwell, Luxi Serif or Times if available.)

    # Adjust the window size, etc.:
    _axset!(ax, "XLim", [-1.05, 1], "YLim", [-1.8, 1.8])
    ax.props.Visible = "off"
    hold(ax, false)
    ax.output = (h,)
    return ax
end

"""
    ax = cheb2logo()

Port of cheb2logo.m: the (unofficial) Chebfun2 logo: the surface between the
Chebfun logo curve and its copy shifted by 2, with the letters of "chebfun"
and "two", returned as a `ChebAxes`.  (`ax.output = (h,)` holds the text
objects of the first, discarded, figure, as in MATLAB.)
"""
function cheb2logo()
    LW = "LineWidth"
    FS = "FontSize"
    dom = [-1, 0.957]
    ax0 = ChebAxes()
    f = restrict(chebpoly(10), dom)
    plot(ax0, f, LW, 5)
    hold(ax0, true)
    t = -cos.(pi .* collect(2:8) ./ 10) .* 0.99  # Chebyshev extrema (tweaked).
    y = 0 .* t
    chebchars = [string(ch) for ch in "chebfun"]
    h = _mtext!(ax0, t, y, chebchars, FS, 28, "hor", "cen", "vert", "mid")
    _axset!(ax0, "XLim", [-1.02, 1.2], "YLim", [-1.5, 3])
    x = chebfun(x -> x, dom)
    plot(ax0, x + 0.2, f + 2, LW, 5)
    hold(ax0, true)
    f2 = f + 2
    x2 = x + 0.2
    xx = linspace(dom[1], dom[2], 1000)
    fxx = vec(feval(f, xx))
    f2xx = vec(feval(f2, xx))
    ff = [fxx f2xx]

    # (MATLAB: close all, and a new figure.)
    ax = ChebAxes()
    _msurface!(ax, "surf", repeat([0 1], length(xx), 1), -[xx xx], ff)
    _mshading!(ax, "interp")
    ax.props.Colormap = "winter"
    fs = 18
    h1 = _mtext!(ax, y, -t, chebchars, FS, fs, "hor", "cen", "vert", "mid")
    ax.props.View = [-74.5, -32.0]
    t = linspace(t[1], t[end], length(t))
    h2 = _mtext!(ax, 0.5 .* (t .+ 1) .- 0.05, -y .- 0.98, (t .+ 1) .- 0.23,
                 fill("", length(t)), FS, fs, "hor", "cen", "vert", "mid", "Rotation", 10)
    t = t[2:4]
    h3 = _mtext!(ax, 0.5 .* (t .+ 1) .- 0.02, -y[1:3] .- 1, (t .+ 1) .+ 0.028,
                 [string(ch) for ch in "two"], FS, fs, "hor", "cen", "vert", "mid",
                 "Rotation", 10)
    ax.props.View = [-72.5, -20.0]
    ax.props.Visible = "off"
    hold(ax, true)
    Cl = [0.2, 0.2, 1]
    lw = 3
    _mplot!(ax, 0 .* xx, -xx, fxx, LW, lw, "Color", Cl; dim3 = true)
    _mplot!(ax, 0 .* xx .+ 1, -xx, f2xx, "b", LW, lw, "Color", Cl; dim3 = true)
    _mplot!(ax, [0, 1], -dom[2] .* [1, 1], fxx[end] .+ [0, 2], "b", LW, lw, "Color", Cl;
            dim3 = true)
    _mplot!(ax, [0, 1], [1, 1], [1, 3], "b", LW, lw, "Color", Cl; dim3 = true)
    ax.props.Colormap = [1 1 1; 0.5 0.5 0.5]
    # (MATLAB sets the font Rockwell if available.)
    _axset!(ax, "xlim", [-0.1, 1])
    hold(ax, false)
    ax.output = (h,)
    return ax
end

# -------------------------------------------------------------- phaseplot ---

# MATLAB hsv(m) colormap.
function _matlab_hsv(m::Integer)
    h = collect(0:m-1) ./ m
    rgb = zeros(m, 3)
    for k in 1:m
        hk = 6 * h[k]
        i = floor(Int, hk)
        fr = hk - i
        p, q, tt = 0.0, 1 - fr, fr
        rgb[k, :] = i == 0 ? [1, tt, p] : i == 1 ? [q, 1, p] : i == 2 ? [p, 1, tt] :
                    i == 3 ? [p, q, 1] : i == 4 ? [tt, p, 1] : [1, p, q]
    end
    return rgb
end

"""
    ax = phaseplot(f)   /   phaseplot(f, [a, b, c, d])   /   phaseplot(f, "classic")
    ax = phaseplot(f, "caxis", [theta, theta + 2pi])

Port of phaseplot.m: phase portrait of the complex function `f` (a Julia
function, evaluated pointwise, or a CHEBFUN) on a 500 x 500 grid of the box
`[a, b] x [c, d]` (default `[-1, 1, -1, 1]`, or the domain of a CHEBFUN):
a surface at height -1 coloured by `arg f(z)` (`CData`, smoothed unless
`"classic"`), with an `hsv` colormap (`ax.props.Colormap`, 600 x 3) and
viewed from above.  Pass `ax::ChebAxes` first to draw into existing axes
(with `hold`, its limits are used).
"""
phaseplot(f, varargin...) = phaseplot(ChebAxes(), f, varargin...)

function phaseplot(axes::ChebAxes, f, varargin...)
    nargin = 1 + length(varargin)
    ## Parse inputs
    classic = false                  # default: smoothed colors
    j = 1
    theta = -pi
    ax = nothing
    while j < nargin
        j = j + 1
        v = varargin[j-1]
        if !_isstr(v)
            ax = Float64.(vec(collect(v)))   # user specifies axes
        elseif _mstr(v) == "classic"
            classic = true                     # user requests classic color scheme
        elseif _mstr(v) == "caxis" && j < nargin
            theta = Float64(varargin[j][1])   # user requests caxis
            j = j + 1
        else
            cheb_error("PHASEPLOT:inputs", "Unrecognized input")
        end
    end

    ## Determine axes
    if ax === nothing
        if ishold(axes)
            ax = [get(axes, "xlim"); get(axes, "ylim")]
        elseif f isa AbstractChebfun
            d = domain(f)
            ax = [d; d]
        else
            ax = [-1.0, 1.0, -1.0, 1.0]
        end
    end

    ## Produce the phase plot
    x = linspace(ax[1], ax[2], 500)
    y = linspace(ax[3], ax[4], 500)
    xx = repeat(reshape(x, 1, :), length(y), 1)
    yy = repeat(y, 1, length(x))
    zz = complex.(xx, yy)
    if classic
        phi = t -> t
    else
        phi = t -> t .- 0.5 .* cos.(1.5 .* t) .^ 3 .* sin.(1.5 .* t)
    end
    fz = f isa AbstractChebfun ? feval(f, zz) : f.(zz)
    cdata = mod.(phi(angle.(fz) .- pi) .+ pi .- theta, 2 * pi) .+ theta
    h = _msurface!(axes, "surf", real.(zz), imag.(zz), -ones(size(zz)), cdata)
    _mset!(h, "EdgeColor", "none")
    _axset!(axes, "CLim", [theta, theta + 2 * pi])
    map = _matlab_hsv(600)
    shift_map = Int(mround(600 * mod(theta, 2 * pi) / (2 * pi)))
    map = circshift(map, (-shift_map, 0))
    axes.props.Colormap = map
    axes.props.View = [0.0, 90.0]
    if !ishold(axes)
        _axset!(axes, "XLim", ax[1:2], "YLim", ax[3:4])
        if ax[2] - ax[1] == ax[4] - ax[3]
            _axset!(axes, "PlotBoxAspectRatio", [1, 1, 1])    # axis square
        else
            _axset!(axes, "DataAspectRatio", [1, 1, 1])       # axis equal
        end
    end
    if !classic
        # transparency makes it less harsh
        for hh in axes.children
            hh.Type in ("surface", "patch") && (hh.FaceAlpha = 0.8)
        end
    end
    _mgrid!(axes, "off")
    axes.output = (h,)
    return axes
end

# --------------------------------------------------------------- chebsnake --

"""
    chebsnake(nodes="cheby", alpha=1)

Port of chebsnake.m: the Chebfun snake game.  The game needs an interactive
figure with keyboard callbacks and sound, which Julia does not have: this
function throws `CHEBFUN:chebsnake:interactive`.  The computational kernel
(the snake curve interpolating the nodes) is `Chebfun._chebsnake_snake`.
"""
function chebsnake(nodes = "cheby", alpha = 1)
    cheb_error("CHEBFUN:chebsnake:interactive",
               "CHEBSNAKE is an interactive game (keyboard callbacks, animation and " *
               "sound) and is not available in Julia.")
end

"""
    chebsnake2(f=nothing, nodes="cheby", alpha=1)

Port of chebsnake2.m: the Chebfun2 snake game; interactive, not available in
Julia (throws `CHEBFUN:chebsnake2:interactive`).
"""
function chebsnake2(f = nothing, nodes = "cheby", alpha = 1)
    cheb_error("CHEBFUN:chebsnake2:interactive",
               "CHEBSNAKE2 is an interactive game (keyboard callbacks, animation and " *
               "sound) and is not available in Julia.")
end

# The snake of chebsnake.m through the (complex) node values y:
# nodes = 1: Chebyshev interpolant, 2: Floater-Hormann rational interpolant
# in equispaced points (values on 5*length(y) equispaced points), 0:
# polynomial interpolant in equispaced points.
function _chebsnake_snake(y::AbstractVector, nodes::Integer)
    y = ComplexF64.(collect(y))
    if nodes == 1
        return chebfun(y)
    elseif nodes == 2
        fhd = min(ceil(Int, 0.4 * sqrt(length(y))), 4)
        yy = linspace(-1, 1, 5 * length(y))
        xx = linspace(-1, 1, length(y))
        ww = _chebsnake_fhweights(length(y) - 1, fhd)
        return bary(yy, y, xx, ww)
    else
        yy = linspace(-1, 1, length(y))
        return polyfit(yy, y, length(y) - 1, domain([-1, 1]))
    end
end

# Weights for Floater-Hormann interpolation.
function _chebsnake_fhweights(n::Integer, fhd::Integer)
    w = zeros(n + 1)
    for l in 0:n
        ji = max(l - fhd, 0)
        jf = min(l, n - fhd)
        sumcoeff = zeros(jf - ji + 1)
        for i in ji:jf
            sumcoeff[i-ji+1] = binomial(fhd, l - i)
        end
        w[l+1] = (-1)^(l - fhd) * sum(sumcoeff)
    end
    return w
end
