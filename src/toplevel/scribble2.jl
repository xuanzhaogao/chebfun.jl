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

Port of scribble2.m. Return a CHEBFUN2 writing the text `s` (letters, numerals,
`' '` and `'!'`), built from a 0/1 bitmap of the text (rank `rk` if given).
Load CairoMakie.jl to use `nargout=0`, which returns the contour plots of the
rank-1, 2, ... approximations as a vector of `ChebAxes` frames.
"""
function scribble2(s::AbstractString = "HAPPY BIRTHDAY LNT!", rk = nothing; nargout::Int = 1)
    Str = _scribble2_bitmap(s)
    if rk !== nothing
        f = chebfun2(flipud(Str), rk)
    else
        f = chebfun2(flipud(Str))
    end
    nargout == 0 || return f
    applicable(_scribble2_plot, f) || throw(ArgumentError("Load CairoMakie.jl to enable scribble2 plotting."))
    return _scribble2_plot(f)
end

function _scribble2_plot end
