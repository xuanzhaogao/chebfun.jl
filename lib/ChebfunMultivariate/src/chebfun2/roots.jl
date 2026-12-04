# Port of @separableApprox/roots.m: zero contours of a SEPARABLEAPPROX, or
# the common roots of two (via CHEBFUN2V/ROOTS).

"""
    r = roots(f)
    r = roots(f, g)
    r = roots(f, g, method)        (method "ms"/"marchingsquares" or "resultant")

Zeros of a SEPARABLEAPPROX (port of @separableApprox/roots.m).  `roots(f)`
returns the zero contours of f as a CHEBFUN (one complex-valued column per
contour, x + i*y, on [-1, 1]).  This command only finds contours when there
is a change of sign, and it can also group intersecting contours in a
non-optimal way.  `roots(f, g)` returns the isolated common roots of f and g
(see `roots(::ChebFun2v)`).

The contours are found from initial data of the contour matrix of f on a
500 x 500 uniform grid (`contourc`; here a clean-room marching-squares
implementation), interpolated by a cubic spline in arclength (MATLAB
`interp1(..., 'spline')`) and refined by Newton steps.
"""
function roots(f::SeparableApprox, g = nothing, varargin...; nargout::Int = 1)
    # Check for empty chebfun input:
    isempty(f) && return Float64[]

    dom = f.domain
    scl = norm(dom, Inf)

    if g === nothing   # Seek zero curves of scalar function
        if length(f) == 1  # Special case: f has rank 1:
            cols = f.cols
            rows = f.rows
            yrts = im .* (vec(collect(roots(cols))) .+ floatmin(Float64))
            xrts = vec(collect(roots(rows))) .+ floatmin(Float64) * im # Add complex to ensure it's not real
            r = ChebFun()
            # Go though col(yrts) = 0, make into a horizontal line:
            d = rows.domain
            len = (d[end] - d[1]) / 2
            for j in eachindex(yrts)
                yj = yrts[j]
                fj = chebfun(x -> (len * (x + 1) + d[1]) + yj)
                r = horzcat(r, fj)
            end
            # Go though row(xrts) = 0, make into a vertical line:
            d = cols.domain
            len = (d[end] - d[1]) / 2
            for j in eachindex(xrts)
                xj = xrts[j]
                fj = chebfun(x -> im * (len * (x + 1) + d[1]) + xj)
                r = horzcat(r, fj)
            end
            return r
        elseif isreal(f)  # Main case: zero curves for real function
            # We seek accurate chebfun representations of each component of
            # the zero curve.  First we call the contourc function to get
            # initial data points, which typically will lie on the zero curve
            # to 5-6 digit accuracy and will be smoothly spaced along it to
            # 2-3 digit accuracy.  The choice n = 502 is used to get a grid
            # that does not involve the boundary of the domain.
            n = 502
            x = linspace(dom[1], dom[2], n)
            x = x[2:end-1]
            y = linspace(dom[3], dom[4], n)
            y = y[2:end-1]
            xx, yy = _sa_meshgrid(x, y)
            vals = feval(f, xx, yy)
            C = _chebfun2_contourc(x, y, vals, 0 .* [1, 1])
            fx, fy = grad(f; nargout = 2)
            gradf = data -> feval(fx, real(data), imag(data)) .+
                            im .* feval(fy, real(data), imag(data))
            fval = data -> feval(f, real(data), imag(data))
            vscl = vscale(f)

            # The construction of chebfuns proceeds by improving the accuracy
            # of the curves component by component, using complex arithmetic
            # for convenience.
            j = 1
            r = ChebFun()
            lenC = isempty(C) ? 0 : maximum(size(C))
            while j < lenC
                k = j + Int(C[2, j])
                D = C[:, j+1:k]
                data = D[1, :] .+ im .* (D[2, :] .+ floatmin(Float64))
                ii = findall(abs.(diff(data)) .< 1e-8 * scl)
                deleteat!(data, ii)                      # eliminate repetitions
                npts = length(data)
                err = 999.0
                errnew = 1e-2
                stepno = 0
                curvenew = chebfun(data)
                curve = curvenew
                while (errnew < err) && (stepno < 6)
                    stepno = stepno + 1
                    err = errnew
                    curve = curvenew
                    s = vcat(0.0, cumsum(abs.(diff(data))))  # empirical arclength
                    s = 2 .* s ./ s[end] .- 1                 # normalize to [-1,1]
                    data = _sa_interp1spline(s, data, chebpts(length(data)))  # interpolate
                    curvenew = chebfun(data)                 # make chebfun
                    data = _sa_tocol(feval(curvenew, chebpts(npts)))  # sample finely
                    data = _sa_snap(data, dom, scl)          # snap to boundary
                    ff = fval(data)                          # function values
                    gg = gradf(data)                         # gradient values
                    errnew = norm(ff, Inf) / vscl            # max rel error
                    data = data .- ff .* (gg ./ abs.(gg) .^ 2)  # Newton step
                    curvenew = chebfun(data)                 # make chebfun
                    curvenew = simplify(curvenew)            # simplify it
                end
                j = k + 1
                r = horzcat(r, curve)
            end
            return r
        else  # Function is complex-valued: reduce to real case
            r = roots(vertcat(real(f), imag(f)))
            if !isempty(r)
                r = r[:, 1] .+ im .* r[:, 2]
            end
            return r
        end
    elseif g isa SeparableApprox  # seek zero points of vector function
        # TODO: This should not call chebfun2v directly.
        return roots(chebfun2v(f, g), varargin...; nargout = nargout)
    end
    cheb_error("CHEBFUN:SEPARABLEAPPROX:roots:inputs", "Unrecognised input arguments.")
end

# MATLAB interp1(s, data, xq, 'spline') for a (complex) column of data.
_sa_interp1spline(s, data, xq) = vec(_mspline(collect(s), permutedims(collect(data)), collect(xq)))

# Adjust endpoints to snap to boundary of domain (subfunction SNAP of
# @separableApprox/roots.m).
function _sa_snap(d, dom, scl)
    d = copy(d)
    n = length(d)
    if abs(real(d[1]) - dom[2]) < 0.02 * scl                 # snap to right bndry
        dx0 = dom[2] - real(d[2])
        dx = real(d[1] - d[2])
        d[1] = d[2] + (dx0 / dx) * (d[1] - d[2])
    end
    if abs(real(d[n]) - dom[2]) < 0.02 * scl
        dx0 = dom[2] - real(d[n-1])
        dx = real(d[n] - d[n-1])
        d[n] = d[n-1] + (dx0 / dx) * (d[n] - d[n-1])
    end
    if abs(real(d[1]) - dom[1]) < 0.02 * scl                 # snap to left bndry
        dx0 = dom[1] - real(d[2])
        dx = real(d[1] - d[2])
        d[1] = d[2] + (dx0 / dx) * (d[1] - d[2])
    end
    if abs(real(d[n]) - dom[1]) < 0.02 * scl
        dx0 = dom[1] - real(d[n-1])
        dx = real(d[n] - d[n-1])
        d[n] = d[n-1] + (dx0 / dx) * (d[n] - d[n-1])
    end
    if abs(imag(d[1]) - dom[4]) < 0.02 * scl                 # snap to top bndry
        dy0 = dom[4] - imag(d[2])
        dy = imag(d[1] - d[2])
        d[1] = d[2] + (dy0 / dy) * (d[1] - d[2])
    end
    if abs(imag(d[n]) - dom[4]) < 0.02 * scl
        dy0 = dom[4] - imag(d[n-1])
        dy = imag(d[n] - d[n-1])
        d[n] = d[n-1] + (dy0 / dy) * (d[n] - d[n-1])
    end
    if abs(imag(d[1]) - dom[3]) < 0.02 * scl                 # snap to bottom bndry
        dy0 = dom[3] - imag(d[2])
        dy = imag(d[1] - d[2])
        d[1] = d[2] + (dy0 / dy) * (d[1] - d[2])
    end
    if abs(imag(d[n]) - dom[3]) < 0.02 * scl
        dy0 = dom[3] - imag(d[n-1])
        dy = imag(d[n] - d[n-1])
        d[n] = d[n-1] + (dy0 / dy) * (d[n] - d[n-1])
    end
    return d
end
