# Port of the top-level fov.m.

"""
    F = fov(A)
    F = fov(A, pref)
    F, lineSegs, theta = fov(A[, pref]; nargout = 3)

Port of fov.m: field of values (numerical range) of the matrix `A`.

`fov(A)`, where `A` is a square matrix, returns a CHEBFUN `F` with domain
[0, 2*pi].  The image `F([0 pi])` is a curve describing the extreme points of
the boundary of the field of values of `A`, a convex region in the complex
plane.

For a generic matrix, the boundary of the field of values is smooth and all
boundary points are extreme points.  If `A` is normal, the field of values is
the convex hull of the eigenvalues of `A`, so the extreme points consist only
of the eigenvalues and hence `F` has one constant piece for each eigenvalue,
so it is not continuous on [0, 2*pi].

The numerical abscissa of `A` is equal to `max(real(F))`, though this is much
better computed as `max(real(eig(A + A')))/2`.

The algorithm used is that of C. R. Johnson, Numerical determination of the
field of values of a general complex matrix, SIAM J. Numer. Anal. 15 (1978),
595-602.

`fov(A, PREF)` allows the preferences in the CHEBFUNPREF `PREF` to be used in
constructing `F`.  Note that `PREF.splitting` will always be set to true by
FOV and the domain will always be [0, 2*pi].

`F, LINESEGS, THETA = fov(A; nargout = 3)` also returns a quasimatrix
`LINESEGS` whose columns are CHEBFUN objects defining the line segments
connecting up the extreme points and a vector `THETA` specifying the values
in [0, 2*pi] where the discontinuities in `F` occur (computed only when
`nargout > 1`, as in MATLAB).  A scalar `A` is a 1 x 1 matrix.

Example (boundary has a corner):

    A = [0 1 0 ; 0 0 0 ; 0 0 1]
    F, lineSegs = fov(A; nargout = 2)
"""
function fov(A, pref = nothing; nargout::Int = 1)
    # (A MATLAB scalar is a 1 x 1 matrix.)
    A = A isa Number ? fill(A, 1, 1) : A

    if pref === nothing
        # Obtain preferences:
        pref = chebfunpref()
    else
        # (MATLAB value semantics: do not modify the caller's preferences.)
        pref = chebfunpref(pref)
    end

    # Set splitting to 'on' and the domain to [0, 2*pi].
    pref.splitting = true
    pref.domain = [0, 2 * pi]

    # Construct a CHEBFUN of the FOV curve, and try to merge any unnecessary
    # breakpoints out of the result:
    f = chebfun(VecOp(theta -> _fov_fovCurve(theta, A)), pref)
    f = merge(f)

    if nargout == 1
        return f
    end

    ## LINESEGS - implemented by Michael Overton
    # Look for possible discontinuities at any break points. The boundary of the
    # field of values may have corners, but it is continuous: hence the need
    # sometimes for linear interpolation connecting up the sets of extreme points.

    ends = f.domain       # Break points are between 0 and 2*pi.
    delta = 1e-14         # Must be bigger than machine precision but not much
                          # bigger: if it is too small spurious line segments will
                          # have tiny length, which hardly matters.
    if any(diff(ends) .< delta)
        delta = minimum(diff(ends)) / 3
    end
    m = length(ends) - 1  # Number of pieces

    # Get the values to the left and right of break points. The first break point
    # is zero, which wraps around to 2*pi and needs special treatment. Exclude the
    # right end point 2*pi.
    lVal = vec(collect(feval(f, ends[1:end-1], "left")))   # Values to left of break points.
    lVal = [feval(f, ends[end], "left"); lVal[2:end]]      # Value to left of 2*pi.
    rVal = vec(collect(feval(f, ends[1:end-1], "right")))  # Values to right of break points.

    # Determine which points correspond to discontinuities:
    tol = 10 * delta * mmaximum(abs.([lVal; rVal]))
    discont = abs.(lVal .- rVal) .> tol

    # Define additional CHEBFUNs for the line segments joining discontinuities.
    # (First idea was to do this by inserting tiny intervals with steep slopes
    # into the CHEBFUN f, but this leads to loss of accuracy.) Each column of
    # lineSegs represents a line in the complex plane connecting the points
    # lVal(j) and rVal(j) to each other, along with the corresponding theta
    # value in [0,2*pi].
    theta = ends[1:m][discont]
    lineSegs = chebfun(permutedims([lVal[discont] rVal[discont]]), [-1, 1],
                       "tech", ChebTech2)

    return f, lineSegs, theta
end

function _fov_fovCurve(theta, A)
    z = fill(complex(NaN), size(theta))
    for j in 1:length(theta)
        r = exp(im * theta[j])
        B = r * A
        H = (B + B') / 2
        F = eigen(H)
        X, D = F.vectors, F.values
        _, k = mfindmax(real.(D))
        v = X[:, k]
        # (MATLAB evaluates v'*A*v left to right; v'*v is real.)
        z[j] = ((v' * A) * v) / real(v' * v)
    end
    return z
end

export fov
