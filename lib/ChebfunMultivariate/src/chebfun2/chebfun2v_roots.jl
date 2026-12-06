# Port of @chebfun2v/roots.m: common zeros of the two components of a
# CHEBFUN2V, by a hidden-variable resultant method with Bezout resultants and
# subdivision [Nakatsukasa, Noferini & Townsend, 2013], or by marching
# squares (zero contours of both components, their intersections, Newton).
# Includes a port of Douglas M. Schwarz's INTERSECTIONS (BSD license, see
# below).

"""
    r = roots(F::ChebFun2v)
    r = roots(F, "resultant")
    r = roots(F, "ms")              (or "marchingsquares")
    x, y = roots(F, ...; nargout = 2)

Common zeros of the two components of a CHEBFUN2V in their domain, assuming
that the solution set is zero-dimensional (port of @chebfun2v/roots.m).
`r` is an n x 2 matrix of the x- and y-values of the solutions; with
`nargout = 2` the x- and y-values are returned as two vectors.  The default
is the resultant method (Bezout resultants with subdivision) if the maximal
degree of the components is at most 200 and marching squares otherwise.
`roots(f, g)` for two CHEBFUN2 objects calls this method.
"""
function roots(F::ChebFun2v, varargin...; nargout::Int = 1)
    # Maximum degree for resultant method:
    max_degree = 200

    # Empty check:
    if isempty(F)
        return Float64[]
    end

    f = F.components[1]
    g = F.components[2]
    nf, mf = length(f; nargout = 2)
    ng, mg = length(g; nargout = 2)
    # Maximum degree:
    dd = max(mf, nf, mg, ng)

    validArgs = ("ms", "marchingsquares", "resultant")
    if length(varargin) > 0 && !any(_sa_streq(varargin[1], a) for a in validArgs)
        cheb_error("CHEBFUN:CHEBFUN2V:roots:badInput", "Unrecognised optional argument.")
    end

    if isempty(varargin)
        # If rootfinding method has not been defined, then use resultant if
        # degrees are small:
        if dd <= max_degree
            xroots, yroots = _c2v_roots_resultant(F)
        else
            xroots, yroots = _c2v_roots_marchingSquares(F)
        end
    elseif _sa_streq(varargin[1], "resultant")
        # If the user wants the resultant method, then use it:
        xroots, yroots = _c2v_roots_resultant(F)
    elseif _sa_streq(varargin[1], "ms") || _sa_streq(varargin[1], "marchingsquares")
        # If the user wants the marching squares method, then use it:
        xroots, yroots = _c2v_roots_marchingSquares(F)
    else
        # Print error. Unknown method.
        cheb_error("CHEBFUN2V:ROOTS:METHOD", "Unknown rootfinding method.")
    end

    if nargout <= 1
        return hcat(xroots, yroots)
    else
        return xroots, yroots
    end
end

##########################################################################
#######################      RESULTANT METHOD        ######################
##########################################################################

function _c2v_roots_resultant(F::ChebFun2v)
    # extract out the two CHEBFUN2 objects.
    f = F.components[1]
    g = F.components[2]

    # Useful parameters
    rect = f.domain    # rectangular domain of CHEBFUN2.
    nf, mf = length(f; nargout = 2)
    ng, mg = length(g; nargout = 2)
    dd = max(mf, nf, mg, ng)          # max degree
    max_degree = Float64(min(16, dd)) # subdivision threshold degree, also used at half size
    reg_tol = 1e-15                   # Regularization (for Bezoutian)
    domain_overlook = 1e-10           # start by looking for zeros on larger domain.
    donewton = false                  # Newton polishing?
    multitol = sqrt(eps())            # for multiple roots we do not go for more than sqrt(eps);

    # Consider a slightly large domain to make sure we get all the roots along
    # edges.
    # domain width (attempt to make scale invariant)
    xwid = (rect[2] - rect[1]) / 2
    ywid = (rect[4] - rect[3]) / 2
    xmax = rect[2] + xwid * domain_overlook
    xmin = rect[1] - xwid * domain_overlook
    ymax = rect[4] + ywid * domain_overlook
    ymin = rect[3] - ywid * domain_overlook

    subdividestop = 2 * mpower(1 / 2, (mlog(16) - mlog(dd)) / mlog(0.79))  # subdivision threshold
    subdividestop = min(subdividestop, 1 / 4)

    # initial scaling to O(1)
    f = mrdivide(f, abs(f.pivotValues[1]))
    g = mrdivide(g, abs(g.pivotValues[1]))

    xroots, yroots = _c2v_subrootsreptwo(f, g, xmin, xmax, ymin, ymax, xwid, ywid, reg_tol,
                                         max_degree, subdividestop)
    # ballpark obtained, next do local bezoutian refinement

    fx, fy = gradient(chebfun2(f, rect); nargout = 2)
    gx, gy = gradient(chebfun2(g, rect); nargout = 2)

    ##### subdivision for accuracy when dynamical range is an issue ########
    # find region in which roots might have been missed
    Fc = chebcoeffs2(f)
    Gc = chebcoeffs2(g)

    xpts = linspace(xmin, xmax, 2 * max(size(Fc, 2), size(Gc, 2)))
    ypts = linspace(ymin, ymax, 2 * max(size(Fc, 1), size(Gc, 1)))

    xx, yy = _sa_meshgrid(xpts, ypts)
    FX = feval(fx, xx, yy)
    FY = feval(fy, xx, yy)
    GY = feval(gy, xx, yy)
    GX = feval(gx, xx, yy)
    FG = abs.(FX .* GY .- FY .* GX)                    # Bezout conditioning
    FpG = abs.(feval(f, xx, yy)) .+ abs.(feval(g, xx, yy))  # function values

    # dangerous region (Bezout might have missed)
    FGG = (log10.(FpG .+ eps()) .< -6) .& (log10.(FG ./ mmaximum(vec(FG)) .+ eps()) .< -12)
    if sum(FGG) > 0  # Bezout could have missed these, do local search
        xxl = Float64[]
        yyl = Float64[]
        for i in 1:size(FGG, 1)
            for j in 1:size(FGG, 2)
                if FGG[i, j]
                    s = svdvals([FX[i, j] FY[i, j]; GX[i, j] GY[i, j]])
                    Jacobs = 1 / s[end]   # conditioning of original problem
                    if Jacobs < 1e15      # give up if solution is too ill conditioned
                        push!(xxl, xpts[j])
                        push!(yyl, ypts[i])
                    end
                end
            end
        end

        xdis = xpts[2] - xpts[1]
        ydis = ypts[2] - ypts[1]
        m = _c2v_blockingxy(xxl, yyl, max(xdis, ydis) * 1.1)
        for i in 1:(isempty(m) ? 0 : maximum(m))
            xnow = xxl[m .== i]
            ynow = yyl[m .== i]
            # local (second) bez
            xt, yt = _c2v_subrootsreptwo(f, g, minimum(xnow) - xdis, maximum(xnow) + xdis,
                                         minimum(ynow) - ydis, maximum(ynow) + ydis, xwid, ywid,
                                         reg_tol, max_degree)
            xroots = [xroots; xt]
            yroots = [yroots; yt]
        end
    end

    # xroots,yroots should contain solutions (condnum<1e14) and maybe more.
    tolblock = xwid * min(3e-3, 1 / (10 * dd))   # clustering threshold
    m = _c2v_blockingxy(xroots, yroots, tolblock)
    z = xroots .+ im .* yroots
    xroots = Float64[]
    yroots = Float64[]

    tolbdefault = min(5 * xwid * sqrt(multitol), tolblock)   # local bezout width
    for i in 1:(isempty(m) ? 0 : maximum(m))
        znow = z[m .== i]
        xnow = real.(znow)
        ynow = imag.(znow)
        mx = mmean(xnow)
        my = mmean(ynow)
        J = [feval(fx, mx, my) feval(fy, mx, my); feval(gx, mx, my) feval(gy, mx, my)]
        s = svdvals(J)
        Jacobs = 1 / s[end]                # original conditioning
        Jacobsbez = 1 / abs(det(J))        # Bezout conditioning
        tolb = max(tolbdefault, eps() * 100 * Jacobsbez)
        tolb = min(tolb, xwid * 1e-2)      # give up if Jacobs too large
        # local (second) bez no subdivision
        xrootsnow, yrootsnow = _c2v_subrootsreptwo(f, g, minimum(xnow) - tolb,
                                                   maximum(xnow) + tolb, minimum(ynow) - tolb,
                                                   maximum(ynow) + tolb, xwid, ywid, 0.0,
                                                   max_degree)

        xxx = Float64[]
        yyy = Float64[]
        if length(xrootsnow) >= 1
            if Jacobs < 1e10   # only for well-conditioned roots
                tolbb = max(xwid * multitol, Jacobs * 1000 * eps())
                for j in 1:length(xrootsnow)
                    # local (second) bez
                    xxj, yyj = _c2v_subrootsreptwo(f, g, xrootsnow[j] - tolbb,
                                                   xrootsnow[j] + tolbb, yrootsnow[j] - tolbb,
                                                   yrootsnow[j] + tolbb, xwid, ywid, 0.0,
                                                   max_degree / 2)
                    xxx = [xxx; xxj]
                    yyy = [yyy; yyj]
                end
            else
                xxx = xrootsnow
                yyy = yrootsnow
            end
        end
        xroots = [xroots; xxx]
        yroots = [yroots; yyy]
    end

    # finally collapse close roots
    xrootsnow = Float64[]
    yrootsnow = Float64[]
    mm = _c2v_blockingxy(xroots, yroots, xwid * sqrt(eps()) * 10)
    for ii in 1:(isempty(mm) ? 0 : maximum(mm))
        xtmp = xroots[mm .== ii]
        ytmp = yroots[mm .== ii]
        res = zeros(length(xtmp))
        for ij in 1:length(xtmp)
            res[ij] = norm([feval(f, xtmp[ij], ytmp[ij]), feval(g, xtmp[ij], ytmp[ij])])
        end
        mres, IX = mfindmin(res)
        if mres < 1e-10
            push!(xrootsnow, xtmp[IX])
            push!(yrootsnow, ytmp[IX])
        end
    end
    xroots = xrootsnow
    yroots = yrootsnow

    if donewton   # optional Newton update (don't do by default)
        xroots, yroots = _c2v_newtonupdate(f, g, xroots, yroots)
    end

    # discard roots safely outside initial domain
    xmax = xmax - xwid * domain_overlook     # original domain
    xmin = xmin + xwid * domain_overlook
    ymax = ymax - ywid * domain_overlook
    ymin = ymin + ywid * domain_overlook

    ii = findall((xroots .< xmax + xwid * 1e-15) .& (xroots .> xmin - xwid * 1e-15) .&
                 (yroots .< ymax + ywid * 1e-15) .& (yroots .> ymin - ywid * 1e-15))
    xroots = xroots[ii]
    yroots = yroots[ii]
    for i in 1:length(xroots)
        # push outliers to boundary
        xroots[i] > xmax && (xroots[i] = xmax)
        xroots[i] < xmin && (xroots[i] = xmin)
        yroots[i] > ymax && (yroots[i] = ymax)
        yroots[i] < ymin && (yroots[i] = ymin)
    end

    return xroots, yroots
end

# Execute subdivision and if degrees small enough, run bezout.
function _c2v_subrootsreptwo(f, g, xmin, xmax, ymin, ymax, xwid, ywid, tolreg, maxd,
                             subdividestop = 0.008)
    xroots = Float64[]
    yroots = Float64[]
    if xmin == xmax || ymin == ymax
        return xroots, yroots   # empty domain
    end

    approx_tol = 1e-13                     # Approximation accuracy.
    magicnum = 0.004849834917525           # 'magic number'
    honournum = -0.0005194318842611        # 'honourary number'

    ends = [xmin, xmax, ymin, ymax]
    # sample at a bit more than maxd points
    fcoef = _c2v_cheb2(f, ends, approx_tol, maxd + 2)
    gcoef = _c2v_cheb2(g, ends, approx_tol, maxd + 2)

    # subdivision test
    if (xmax - xmin) > xwid * subdividestop || (ymax - ymin) > ywid * subdividestop
        # subdivide only if domain is not too small
        if (size(fcoef, 1) > maxd && size(fcoef, 2) > maxd) ||
           (size(gcoef, 1) > maxd && size(gcoef, 2) > maxd)
            # subdivide in both x,y
            xmed = (xmax + xmin) / 2 - magicnum * (xmax - xmin) / 2
            ymed = (ymin + ymax) / 2 - honournum * (ymax - ymin) / 2
            xroots1, yroots1 = _c2v_subrootsreptwo(f, g, xmin, xmed, ymin, ymed, xwid, ywid,
                                                   tolreg, maxd, subdividestop)
            xroots12, yroots12 = _c2v_subrootsreptwo(f, g, xmed, xmax, ymin, ymed, xwid, ywid,
                                                     tolreg, maxd, subdividestop)
            xroots2, yroots2 = _c2v_subrootsreptwo(f, g, xmin, xmed, ymed, ymax, xwid, ywid,
                                                   tolreg, maxd, subdividestop)
            xroots22, yroots22 = _c2v_subrootsreptwo(f, g, xmed, xmax, ymed, ymax, xwid, ywid,
                                                     tolreg, maxd, subdividestop)
            xroots = [xroots; xroots1; xroots2; xroots12; xroots22]
            yroots = [yroots; yroots1; yroots2; yroots12; yroots22]
            return xroots, yroots
        elseif size(fcoef, 1) > maxd || size(gcoef, 1) > maxd
            # subdivide in y
            ymed = (ymin + ymax) / 2 - magicnum * (ymax - ymin) / 2
            xroots1, yroots1 = _c2v_subrootsreptwo(f, g, xmin, xmax, ymin, ymed, xwid, ywid,
                                                   tolreg, maxd, subdividestop)
            xroots12, yroots12 = _c2v_subrootsreptwo(f, g, xmin, xmax, ymed, ymax, xwid, ywid,
                                                     tolreg, maxd, subdividestop)
            xroots = [xroots; xroots1; xroots12]
            yroots = [yroots; yroots1; yroots12]
            return xroots, yroots
        elseif size(fcoef, 2) > maxd || size(gcoef, 2) > maxd
            # subdivide in x
            xmed = (xmax + xmin) / 2 - honournum * (xmax - xmin) / 2
            xroots1, yroots1 = _c2v_subrootsreptwo(f, g, xmin, xmed, ymin, ymax, xwid, ywid,
                                                   tolreg, maxd, subdividestop)
            xroots12, yroots12 = _c2v_subrootsreptwo(f, g, xmed, xmax, ymin, ymax, xwid, ywid,
                                                     tolreg, maxd, subdividestop)
            xroots = [xroots; xroots1; xroots12]
            yroots = [yroots; yroots1; yroots12]
            return xroots, yroots
        end
    else
        # didn't resolve, sample at more than maxd points but not too much
        fcoef = _c2v_cheb2(f, ends, approx_tol, mround(1.5 * maxd))
        gcoef = _c2v_cheb2(g, ends, approx_tol, mround(1.5 * maxd))
    end

    F = fcoef
    G = gcoef
    isempty(F) && (F = zeros(1, 1))
    isempty(G) && (G = zeros(1, 1))
    if (2 - eps() * 10) * abs(F[end, end]) > sum(abs, F) ||
       (2 - eps() * 10) * abs(G[end, end]) > sum(abs, G)
        # 'no roots here!'
    else
        if min(minimum(size(F)), minimum(size(G))) <= 1
            if length(F) <= 1 && length(G) <= 1   # constant
                if abs(F[1]) <= 1e-15 && abs(G[1]) <= 1e-15
                    # flat 0; just say middle point is 0
                    xroots = [(xmax + xmin) / 2]
                    yroots = [(ymax + ymin) / 2]
                else
                    xroots = Float64[]
                    yroots = Float64[]
                end
            else
                xroots, yroots = _c2v_onevar(F, G, xmin, xmax, ymin, ymax)
            end
        else
            xroots, yroots = _c2v_runbezval(F, G, xmin, xmax, ymin, ymax, tolreg)
        end
    end
    return xroots, yroots
end

# Run bezout (core code): form Bezout matrix polynomial and solve the
# eigenproblem, then find the other variable.
function _c2v_runbezval(F, G, xmin, xmax, ymin, ymax, tol)
    mc = size(F, 1) - 1 + size(G, 1) - 1 + 1   # # of sampling points (degree of B(y))
    mc = max(mc, 2)

    magicnum = 0.004849834917525   # 'magic number'

    doswap = false

    # swap x and y if appropriate
    if max(size(F, 1), size(G, 1)) * (size(F, 2) + size(G, 2)) >
       max(size(F, 2), size(G, 2)) * (size(F, 1) + size(G, 1))
        F = collect(F')
        G = collect(G')
        doswap = true
        mc = size(F, 1) - 1 + size(G, 1) - 1 + 1
    end

    ############### form B and regularize ###############
    B0 = _c2v_formBez(F, G, magicnum)   # sample Bezoutian at 'magic number'

    # now form Bezoutians at Chebyshev points
    x = chebpts(mc)
    nB = size(B0, 1)
    B = zeros(nB, nB, mc)
    Bsum = zeros(size(B0))
    for i in 1:mc
        B[:, :, i] = _c2v_formBez(F, G, x[i])
        Bsum = Bsum .+ abs.(B[:, :, i])
    end

    if tol == 0  # no regularization
        k = 0
    else
        ########## REGULARIZATION parameter ##########
        # extract lower-right part of Bezoutian
        d = diag(B0)
        for i in 1:size(B0, 1)
            d[i] = maximum(abs, Bsum[1:i, 1:i])
        end
        maxd = maximum(abs, d)
        m = findall(abs.(d) ./ maxd .> tol)
        if isempty(m)
            k = 0
        else
            offd = zeros(m[1] - 1)
            for i in 1:m[1]-1
                offd[i] = maximum(abs, Bsum[i+1:end, 1:i])
            end
            mm = findall(offd ./ maxd .< sqrt(tol))
            if isempty(mm)
                m[1] = 1
            else
                m[1] = maximum(mm)
            end
            k = max(m[1] - 1, 0)
        end
    end

    if mc < 2
        ei = Float64[]
    else
        B = B[k+1:end, k+1:end, :]   # regularize

        ns = size(B)
        BB = reshape(B, ns[1], ns[1] * ns[3])
        CC = _c2v_matrixChebfft(BB)
        for i in 1:mc
            B[:, :, i] = CC[:, (i-1)*size(B, 1)+1:i*size(B, 1)]
        end

        # cutoff negligible B
        nrmB = norm(B[:, :, end])
        ii = size(B, 3)
        for i in 1:size(B, 3)
            ii = i
            if norm(B[:, :, i]) / nrmB > 10 * eps()
                break
            end
        end
        B = B[:, :, ii:end]
        ns = size(B)

        # diagonal balancing (optional)
        Dori = _c2v_balancecong(B0[k+1:end, k+1:end])
        for i in 1:size(B, 3)
            B[:, :, i] = Dori * B[:, :, i] * Dori
            B[:, :, i] = rot180(B[:, :, i])   # fliplr,ud
        end

        ############### done forming B, now solve polyeig ###############
        # colleague QZ (most stable but slow)
        nrm = norm(BB) / ns[1]   # scale as suggested as Van Dooren
        ei = _c2v_chebT1rtsmatgep(B ./ nrm)
    end
    sel = (abs.(real.(ei)) .<= 1 + 10 * eps()) .& (abs.(imag.(ei)) .< sqrt(eps()) * 10)
    yreal = sort(real.(ei[sel]))::Vector{Float64}

    # finally obtain x-values
    return _c2v_xunivariate(F, G, xmin, xmax, ymin, ymax, yreal, doswap)
end

# Compute x-values from y; collapse if near-multiple y-values are present.
function _c2v_xunivariate(F, G, xmin, xmax, ymin, ymax, y, doswap)
    ncoeffs1, ncoeffs2 = size(G, 2), size(F, 2)
    magicnum = 0.004849834917525   # 'magic number'
    ep = 10 * eps()                # tolerance for collapsing
    dist = abs.(y .- [y[2:end]; 2])
    y = y[dist .> ep]

    xreal = magicnum * ones(length(y))
    xtmp = Float64[]
    ytmp = Float64[]
    for j in 1:length(y)
        if xreal[j] == magicnum
            # compute coefficients via vandermonde vector
            vy = _c2v_vandercheb(y[j], size(G, 1))
            coef1 = vec(transpose(vy) * G)
            vy = _c2v_vandercheb(y[j], size(F, 1))
            coef2 = vec(transpose(vy) * F)

            # find roots of two univariate polys via colleague
            rts1 = _c2v_univariate_roots(coef1, 10 * 1e-8)
            rts2 = _c2v_univariate_roots(coef2, 10 * 1e-8)
            # collapse nearby roots if any (deal with multiple roots)
            dist = abs.(rts1 .- [rts1[2:end]; 2])
            rts1 = rts1[dist .> 10 * ep]
            dist = abs.(rts2 .- [rts2[2:end]; 2])
            rts2 = rts2[dist .> 10 * ep]
            rts = sort([rts1; rts2])
            res = ones(length(rts))

            # compute function values
            for i in 1:length(rts)
                res[i] = _chebfun2v_rootResidual(coef1, coef2, ncoeffs1, ncoeffs2, rts[i])
            end

            # adopt depending on the interval size
            if xmax - xmin > 2e-3
                rtscan = rts[res .< 100 * sqrt(eps())]   # candidates for x-values
            elseif xmax - xmin > 1e-7   # local bez
                rtscan = rts[res .< 1e-10]
            else                        # very local (final) bez
                rtscan = rts[res .< 1e-12]
            end

            # collect/collapse candidate roots
            if !isempty(rtscan)
                skipnext = false
                for i in 1:length(rtscan)-1
                    if skipnext
                        skipnext = false
                    else
                        if abs(rtscan[i] - rtscan[i+1]) < 10 * ep
                            skipnext = true
                            vali = _chebfun2v_rootResidual(coef1, coef2, ncoeffs1, ncoeffs2, rtscan[i])
                            valip = _chebfun2v_rootResidual(coef1, coef2, ncoeffs1, ncoeffs2, rtscan[i+1])
                            if vali < valip
                                push!(xtmp, rtscan[i])
                            else
                                push!(xtmp, rtscan[i+1])
                            end
                        else
                            push!(xtmp, rtscan[i])
                        end
                        push!(ytmp, y[j])
                    end
                end
                # last i
                if !skipnext
                    push!(xtmp, rtscan[end])
                    push!(ytmp, y[j])
                end
            end
        end
    end

    if !doswap   # recover if swapped initially
        xval = (xmin + xmax) / 2 .+ (xmax - xmin) / 2 .* xtmp
        yval = (ymin + ymax) / 2 .+ (ymax - ymin) / 2 .* ytmp
    else
        xval = (xmin + xmax) / 2 .+ (xmax - xmin) / 2 .* ytmp
        yval = (ymin + ymax) / 2 .+ (ymax - ymin) / 2 .* xtmp
    end
    return xval, yval
end

@noinline function _chebfun2v_rootResidual(coef1, coef2, ncoeffs1, ncoeffs2, x)
    return max(abs(dot(coef1, _c2v_vandercheb(x, ncoeffs1))),
               abs(dot(coef2, _c2v_vandercheb(x, ncoeffs2))))
end

# Real roots in [-1, 1] of the polynomial with Chebyshev coefficients coef
# (highest degree first), as in xunivariate:
#   if length(coef)<=1 || norm(coef)==0, rts=[];
#   else rts = chebT1rts(coef(find(abs(coef)>0,1,'first'):end)');
#        rts = real(sort(rts(abs(imag(rts))<=itol & abs(rts)<=1+10*eps)));
function _c2v_univariate_roots(coef::AbstractVector, itol)
    if length(coef) <= 1 || norm(coef) == 0
        return Float64[]
    end
    c = coef[findfirst(v -> abs(v) > 0, coef):end]
    rts = _c2v_chebT1rts(c)
    return _c2v_realsort(rts, itol)
end

# real(sort(r(abs(imag(r)) <= itol & abs(r) <= 1+10*eps))) with MATLAB's sort
# (complex values by abs, then angle).
function _c2v_realsort(r, itol)
    isempty(r) && return Float64[]
    sel = r[(abs.(imag.(r)) .<= itol) .& (abs.(r) .<= 1 + 10 * eps())]
    return Float64.(real.(sel[msortperm(sel)]))
end

# When either F or G is constant (or a function of one variable only).
function _c2v_onevar(F, G, xmin, xmax, ymin, ymax)
    doswap = false

    if minimum(size(F)) == 1
        if size(F, 2) == 1
            FF = collect(F')
            GG = collect(G')
            doswap = true
        else
            FF = F
            GG = G
        end
    else
        if size(G, 2) == 1
            FF = collect(G')
            GG = collect(F')
            doswap = true
        else
            FF = G
            GG = F
        end
    end

    if length(FF) == 1
        if abs(FF[1]) < 1e-15
            if minimum(size(GG)) == 1
                gv = vec(GG)
                rx = _c2v_chebT1rts(gv[findfirst(v -> abs(v) > 0, gv):end])
                rr = _c2v_realsort(rx, 1e-8)
            else   # GG is matrix. just take x=0 and find y.
                v = _c2v_vandercheb(0, size(GG, 2))
                gv = GG * v
                rx = _c2v_chebT1rts(gv[findfirst(v -> abs(v) > 0, gv):end])
                rr = _c2v_realsort(rx, 1e-8)
            end
            if size(GG, 1) > size(GG, 2)
                yroots = rr
                xroots = zeros(length(rr))
            else
                xroots = rr
                yroots = zeros(length(rr))
            end
        else
            xroots = Float64[]
            yroots = Float64[]
        end
    else
        fv = vec(FF)
        rx = _c2v_chebT1rts(fv[findfirst(v -> abs(v) > 0, fv):end])
        rx = _c2v_realsort(rx, 1e-8)
        xroots = Float64[]
        yroots = Float64[]
        for j in 1:length(rx)
            vy = _c2v_vandercheb(rx[j], size(GG, 2))
            coef = GG * vy
            if length(coef) <= 1
                if norm(coef) < 1e-15
                    ry = [0.0]
                else
                    ry = Float64[]
                end
            else
                rts2 = _c2v_chebT1rts(coef[findfirst(v -> abs(v) > 0, coef):end])
                ry = _c2v_realsort(rts2, 1e-8)
            end
            yroots = [yroots; ry]
            xroots = [xroots; rx[j] .* ones(length(ry))]
        end
    end
    if doswap
        xt = xroots
        xroots = yroots
        yroots = xt
    end
    xroots = (xmin + xmax) / 2 .+ (xmax - xmin) / 2 .* xroots
    yroots = (ymin + ymax) / 2 .+ (ymax - ymin) / 2 .* yroots
    return xroots, yroots
end

# CHEBT1RTSMATGEP(c): roots of a MATRIX polynomial expressed in a ChebT basis
# via QZ on the colleague matrix pencil of the first kind.  c is an n x n x k
# array, k-1 is the degree, n the matrix size; coefficients ordered highest
# degree down.
function _c2v_chebT1rtsmatgep(c::Array{Float64,3})
    k = size(c, 3)
    n = size(c, 1)

    if k == 2   # linear case
        return _c2v_eig(c[:, :, 2], -c[:, :, 1])
    end

    c = copy(c)
    for ii in 2:k
        c[:, :, ii] = c[:, :, ii] .* (-0.5)   # coefficients
    end
    c[:, :, 3] = c[:, :, 3] .+ 0.5 .* c[:, :, 1]

    N = n * (k - 1)
    A = zeros(N, N)
    # A = diag(oh, n) + diag(oh, -n) with oh = .5*ones(n*(k-2), 1):
    for i in 1:n*(k-2)
        A[i, i+n] = 0.5
        A[i+n, i] = 0.5
    end
    A[end-n+1:end, end-2*n+1:end-n] = Matrix(1.0I, n, n)

    for ii in 1:k-1
        A[1:n, (ii-1)*n+1:ii*n] = c[:, :, ii+1]
    end
    B = Matrix(1.0I, N, N)
    B[1:n, 1:n] = c[:, :, 1]

    return _c2v_eig(A, B)   # Compute roots
end

# MATLAB eig(A, B) (generalized eigenvalues; QZ, or Cholesky for a symmetric
# A and symmetric positive definite B, as MATLAB's default).
function _c2v_eig(A::AbstractMatrix, B::AbstractMatrix)
    if issymmetric(A) && issymmetric(B) && isposdef(B)
        return eigvals(Symmetric(A), Symmetric(B))
    end
    return eigvals(A, B)
end

# CHEBT1RTS(c): roots of a polynomial expressed in a Cheb T basis (highest
# degree first) by using the colleague matrix of the first kind.
function _c2v_chebT1rts(c::AbstractVector)
    if length(c) <= 1
        return Float64[]
    end
    c = collect(float.(c))

    if length(c) == 2   # linear case
        return [-c[2] / c[1]]
    end

    if c[1] == 0
        c[1] = eps() * maximum(c)   # perturb a zero leading coefficient by eps.
    end
    c = -0.5 .* c[end:-1:2] ./ c[1]
    c[end-1] = c[end-1] + 0.5
    nA = length(c)
    # Modified colleague matrix:
    A = zeros(nA, nA)
    for i in 1:nA-1
        A[i, i+1] = 0.5
        A[i+1, i] = 0.5
    end
    A[end, end-1] = 1
    A[1, :] = reverse(c)
    return eigvals(A)   # Compute roots as eig(A)
end

# Forms the Bezoutian using DLP for F, G (matrices) at a specific value of y.
function _c2v_formBez(F, G, y)
    yv = _c2v_vandercheb(y, max(size(F, 1), size(G, 1)))   # Chebyshev-vandermonde form vector

    ff = vec(transpose(yv[end-size(F, 1)+1:end]) * F)
    gg = vec(transpose(yv[end-size(G, 1)+1:end]) * G)

    if length(ff) < length(gg)
        gt = gg
        gg = ff
        ff = gt
    end
    if length(ff) == length(gg)
        ff = [0.0; ff]
        shrink = true
    else
        shrink = false
    end

    B = _c2v_DLPforbez(ff, [zeros(length(ff) - length(gg) - 1); gg])

    if shrink
        B = B[2:end, 2:end]
    end
    return B
end

# DLPforbez constructs the Bezoutian.  Highly specified for Chebyshev
# biroots.  AA is a row (given as a vector of length m), v a column of length
# m - 1.
function _c2v_DLPforbez(AA::AbstractVector, v::AbstractVector)
    m = length(AA)
    k = m - 1
    s = k                           # matrix size and degree
    S = [zeros(1, k + 1); (2 .* v) * transpose(AA)]
    R = transpose(S) .- S
    # Bartel-Stewart algorithm on M'Y+YM=R, M is upper triangular.
    if s == 1
        return fill(R[1, 2], 1, 1)
    end
    Y = zeros(s, s)
    Y[1, :] = R[1, 2:end]
    Y[2, :] = R[2, 2:end] .+ [Y[1, 2:end-1]; 2 * Y[1, end]; 0] .+ [0; Y[1, 1:end-1]]
    for i in 3:k   # backwards substitution
        Y[i, :] = R[i, 2:end] .- Y[i-2, 1:end] .+ [Y[i-1, 2:end-1]; 2 * Y[i-1, end]; 0] .+
                  [0; Y[i-1, 1:end-1]]
    end
    Y[k, :] = Y[k, :] ./ 2
    return Y
end

# Given a set of matrix coefficients (values), return the set of matrix
# coefficients (Chebyshev transform of each entry), highest degree first.
function _c2v_matrixChebfft(A::AbstractMatrix)
    n = size(A, 1)
    k = size(A, 2) / size(A, 1)   # get matrix size and degree.

    if abs(k - mround(k)) > 0
        cheb_error("CHEBFUN:CHEBFUN2V:roots:matrixChebfft:badDegree", "Degree must be integer")
    end
    k = Int(k)

    D = copy(A)
    for jj in 1:n   # for each column of A
        B = A[:, jj:n:n*k]
        C = vals2coeffs(ChebTech2, permutedims(B))   # convert to coefficients.
        D[:, jj:n:n*k] = rotr90(C)                    # assign to output.
    end
    return D
end

# BLOCKINGXY  Produce blocking pattern for data x,y within tolerance delta.
# Elements will be assigned numbers for each class.
function _c2v_blockingxy(x::AbstractVector, y::AbstractVector, delta)
    if isempty(x)
        return Int[]
    end
    IX = msortperm(x)
    xx = x[IX]
    m = ones(Int, length(x))

    ppos = ones(Int, length(x))
    p = 1
    for i in 1:length(x)-1
        if abs(xx[i] - xx[i+1]) > delta
            p = p + 1
            ppos[p] = i + 1
        end
    end
    ppos = ppos[1:p]   # done with x
    q = 0
    for i in 1:p
        q = q + 1
        if i < p
            idx = IX[ppos[i]:ppos[i+1]-1]
        else   # i=p, end
            idx = IX[ppos[i]:end]
        end
        m[idx] .= q
        ynow = y[idx]
        IY = msortperm(ynow)
        yy = ynow[IY]
        for j in 1:length(yy)-1
            if abs(yy[j] - yy[j+1]) > delta
                q = q + 1
                m[IX[ppos[i] .+ IY[j+1:end] .- 1]] .= q
            end
        end
    end
    return m
end

# v = vandercheb(x,n) forms unit vector in vandermonde form:
# v = [T_{n-1}(x); ...; T_0(x)].
function _c2v_vandercheb(x, n)
    v = zeros(n)
    ax = macos(x)
    for i in 1:n
        v[end-i+1] = real(cos((i - 1) * ax))
    end
    return v
end

# Diagonal congruence balancing to make the diagonals of DBD equal.
function _c2v_balancecong(B::AbstractMatrix)
    nB = size(B, 1)
    D = Matrix(1.0I, nB, nB)
    for i in nB-1:-1:1
        if norm(B[i, :]) > 0
            D[i, i] = max(1, sqrt(norm(B[end, :]) / norm(B[i, :])))
        else
            D[i, i] = D[i+1, i+1]
        end
    end
    return D
end

# Newton update: use one iteration of Newton to get 14-15 digits.
function _c2v_newtonupdate(f, g, xroots, yroots, itnum = 1)
    f = chebfun2(f)
    g = chebfun2(g)

    tol = 1e-15
    fx = diff(f, 1, 2)
    fy = diff(f)
    gx = diff(g, 1, 2)
    gy = diff(g)   # derivatives.
    J(x, y) = [feval(fx, x, y) feval(fy, x, y); feval(gx, x, y) feval(gy, x, y)]  # Jacobian
    xroots = collect(Float64, xroots)
    yroots = collect(Float64, yroots)
    for jj in 1:itnum
        r = hcat(xroots, yroots)
        for kk in 1:size(r, 1)
            x0 = [r[kk, 1], r[kk, 2]]
            dx = [1.0]
            iter = 1
            while norm(dx) > 10 * tol && iter < 2
                dx = J(x0[1], x0[2]) \ -[feval(f, x0[1], x0[2]); feval(g, x0[1], x0[2])]  # update
                x0 = dx .+ x0
                iter = iter + 1
            end
            r[kk, :] = x0
        end
        xroots = r[:, 1]
        yroots = r[:, 2]
    end
    return xroots, yroots
end

# Basic bivariate tensor product, nonadaptive constructor: the (truncated)
# matrix of bivariate Chebyshev T coefficients of f on the rectangle ends
# from samples on an n x n grid, highest degree first (MATLAB cheb2(...)
# returns a struct; only its field 'coeffs' is used).
function _c2v_cheb2(f, ends, tol, n)
    x = _c2v_mypoints(n, ends[1:2])
    y = _c2v_mypoints(n, ends[3:4])
    xx, yy = _sa_meshgrid(x, y)
    Fv = feval(f, xx, yy)

    # vertical scale for machine precision
    vscl = max(1, maximum(abs, Fv))   # don't go for more than absolute accuracy.

    # Compute bivariate Chebyshev T coefficients.
    C = chebfun2_vals2coeffs(Fv)
    C = rot180(C)

    # Very simple truncation of the coefficients.
    m = findfirst(vec(maximum(abs.(C); dims = 1)) .> tol * vscl)
    nn = findfirst(vec(maximum(abs.(C); dims = 2)) .> tol * vscl)
    if m === nothing || nn === nothing
        return zeros(0, 0)
    end
    return C[nn:end, m:end]
end

# Get the sample points that correspond to the right grid for a particular
# technology.  (n may be a non-integer, as MATLAB's chebpts allows:
# m = n-1; x = sin(pi*(-m:2:m)/(2*m)).)
function _c2v_mypoints(n, dom)
    # What tech am I based on?:
    tech = chebfunpref().tech
    if tech <: ChebTech2
        if n == mround(n)
            return chebpts(Int(mround(n)), dom, 2)
        end
        m = n - 1
        x = sin.(pi .* collect(-m:2:m) ./ (2 * m))
        return _chebpts_scaleNodes(x, Float64.(dom))
    elseif tech <: ChebTech1
        if n == mround(n)
            return chebpts(Int(mround(n)), dom, 1)
        end
        x = sin.(pi .* (collect(-n+1:2:n-1) ./ (2 * n)))
        return _chebpts_scaleNodes(x, Float64.(dom))
    elseif tech <: TrigTech
        return trigpts(n, dom)
    else
        cheb_error("CHEBFUN:CHEBFUN2V:roots:techType", "Unrecognized technology")
    end
end

##########################################################################
#######################       Marching Squares       ######################
##########################################################################

function _c2v_roots_marchingSquares(f::ChebFun2v)
    fx = f.components[1]
    fy = f.components[2]
    pref = chebfunpref()
    tol = pref.cheb2Prefs.chebfun2eps
    num = 0
    r = zeros(1, 2)
    dom = fy.domain

    nf = f.nComponents
    if nf > 2
        cheb_error("CHEBFUN:CHEBFUN2V:roots:zeroSurface",
                   "CHEBFUN2 is unable to find zero surfaces.")
    end

    if length(fx) == 1 || length(fy) == 1   # one of them is of the form u(x)v(y)
        rows = Vector{Float64}[]
        if length(fx) == 1
            # Find roots of fx.
            rowz = _c2v_vec(roots(fx.rows))
            colz = _c2v_vec(roots(fy.cols))
            for jj in 1:length(rowz)
                rr = _c2v_vec(roots(fy(rowz[jj], :)))
                for kk in 1:length(rr)
                    push!(rows, [rowz[jj], rr[kk]])
                    num = num + 1
                end
            end
            for jj in 1:length(colz)
                rr = _c2v_vec(roots(fy(:, colz[jj])))
                for kk in 1:length(rr)
                    push!(rows, [rr[kk], colz[jj]])
                    num = num + 1
                end
            end
        elseif length(fy) == 1
            # roots lie along these lines
            rowz = _c2v_vec(roots(fy.rows))
            colz = _c2v_vec(roots(fy.cols))
            for jj in 1:length(rowz)
                ff = fx(rowz[jj], :)
                rr = _c2v_vec(roots(ff))
                for kk in 1:length(rr)
                    push!(rows, [rowz[jj], rr[kk]])
                    num = num + 1
                end
            end
            for jj in 1:length(colz)
                rr = _c2v_vec(roots(fx(:, colz[jj])))
                for kk in 1:length(rr)
                    push!(rows, [rr[kk], colz[jj]])
                    num = num + 1
                end
            end
        end
        if num > 0
            r = permutedims(reduce(hcat, rows))
        end
    else
        # Use contourc to get roots to 3-4 digits.
        N = 400
        NewtonFail = false
        rfx = roots(fx)
        rfy = roots(fy)
        # this is on [-1,1] because all zero contours are represented by
        # chebfuns on the default interval.
        x = linspace(-1, 1, N)
        r = zeros(0, 2)
        num = 0

        Rx = _c2v_evalcurves(rfx, x)
        Ry = _c2v_evalcurves(rfy, x)

        for jj in 1:size(Rx, 2)
            rx = Rx[:, jj]
            rlx = real.(rx)
            imx = imag.(rx)
            for kk in 1:size(Ry, 2)
                ry = Ry[:, kk]
                x0, y0 = _c2v_intersections(rlx, imx, real.(ry), imag.(ry))
                if !isempty(x0)
                    r = [r; hcat(x0, y0)]
                    num = num + length(x0)
                end
            end
        end
        # Use a few iterations of Newton to get 14-15 digits.
        ff = fx
        gg = fy
        ffx = diff(ff, 1, 2)
        ffy = diff(ff)
        ggx = diff(gg, 1, 2)
        ggy = diff(gg)   # derivatives.
        J(x, y) = [feval(ffx, x, y) feval(ffy, x, y); feval(ggx, x, y) feval(ggy, x, y)]  # Jacobian

        for kk in 1:size(r, 1)
            x0 = [r[kk, 1], r[kk, 2]]
            dx = [1.0]
            iter = 1
            while norm(dx) > 10 * tol && iter < 15
                dx = _c2v_solve2(J(x0[1], x0[2]), -[feval(ff, x0[1], x0[2]); feval(gg, x0[1], x0[2])])  # update
                x0 = dx .+ x0
                iter = iter + 1
            end
            if norm(dx) < 10 * sqrt(tol)   # we may have diverged so don't always update.
                r[kk, :] = x0
            else
                NewtonFail = true
            end
        end

        # If all the Newton iterations failed then some roots may be
        # inaccurate.
        if NewtonFail
            cheb_warn("CHEBFUN:CHEBFUN2V:roots:newtonFail",
                      "Iterates may have diverged some of the computed roots may be not be accurate.")
        end
    end

    # Remove the roots which lie outside of the domain.
    if !isempty(r)
        keep = (r[:, 1] .<= dom[2] + tol) .& (r[:, 1] .>= dom[1] - tol) .&
               (r[:, 2] .<= dom[4] + tol) .& (r[:, 2] .>= dom[3] - tol)
        r = r[keep, :]
    end

    if num == 0
        return Float64[], Float64[]
    end

    return r[:, 1], r[:, 2]
end

_c2v_vec(x::Number) = [x]
_c2v_vec(x::AbstractArray) = vec(x)

# MATLAB J \ b for the 2x2 Newton systems (a singular J gives Inf/NaN as in
# MATLAB, with a warning there).
function _c2v_solve2(J::AbstractMatrix, b::AbstractVector)
    Fl = lu(J; check = false)
    if issuccess(Fl)
        return Fl \ b
    end
    return fill(NaN, length(b))
end

# Values of the zero curves (complex-valued CHEBFUN columns on [-1, 1]) at
# the points x: a length(x) x ncurves matrix (MATLAB rfx(x(:), :)).
function _c2v_evalcurves(rf, x)
    if rf isa AbstractArray && isempty(rf)
        return zeros(ComplexF64, length(x), 0)
    end
    if (rf isa ChebFun || rf isa Quasimatrix) && isempty(rf)
        return zeros(ComplexF64, length(x), 0)
    end
    V = feval(rf, collect(x))
    V = V isa AbstractVector ? reshape(V, :, 1) : V
    return V
end

#=
INTERSECTIONS Intersections of curves.
   Computes the (x,y) locations where two curves intersect.  The curves
   can be broken with NaNs or have vertical segments.

Version: 1.12, 27 January 2010
Author:  Douglas M. Schwarz
Email:   dmschwarz=ieee*org, dmschwarz=urgrad*rochester*edu
Real_email = regexprep(Email,{'=','*'},{'@','.'})

License:

Copyright (c) 2008, Douglas M. Schwarz
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

    * Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.
    * Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in
      the documentation and/or other materials provided with the distribution

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
POSSIBILITY OF SUCH DAMAGE.

Theory of operation: for two line segments L1 = (x1(1),y1(1))-(x1(2),y1(2))
and L2 = (x2(1),y2(1))-(x2(2),y2(2)) solve the 4x4 system

  [x1(2)-x1(1)       0       -1   0;      [t1;      [-x1(1);
        0       x2(2)-x2(1)  -1   0;   *   t2;   =   -x2(1);
   y1(2)-y1(1)       0        0  -1;       x0;       -y1(1);
        0       y2(2)-y2(1)   0  -1]       y0]       -y2(1)]

for t1, t2 and the intersection (x0, y0); the segments cross if
0 <= t1 <= 1 and 0 <= t2 <= 1.  Only segment pairs whose enclosing
rectangles overlap are tested.  (Robust version: singular systems are
checked for overlapping (colinear) segments, whose intersection is taken at
the middle of the overlap; duplicate points are removed.)
=#
function _c2v_intersections(x1, y1, x2, y2)
    robust = true
    self_intersect = false

    # x1 and y1 must be vectors with same number of points (at least 2).
    if length(x1) < 2 || length(x1) != length(y1)
        cheb_error("CHEBFUN:CHEBFUN2:roots:intersections:badInputs1",
                   "X1 and Y1 must be equal-length vectors of at least 2 points.")
    end
    # x2 and y2 must be vectors with same number of points (at least 2).
    if length(x2) < 2 || length(x2) != length(y2)
        cheb_error("CHEBFUN:CHEBFUN2:roots:intersections:badInputs2",
                   "X2 and Y2 must be equal-length vectors of at least 2 points.")
    end

    # Force all inputs to be column vectors.
    x1 = vec(collect(Float64, x1))
    y1 = vec(collect(Float64, y1))
    x2 = vec(collect(Float64, x2))
    y2 = vec(collect(Float64, y2))

    # Compute number of line segments in each curve and some differences
    # we'll need later.
    n1 = length(x1) - 1
    n2 = length(x2) - 1
    xy1 = hcat(x1, y1)
    xy2 = hcat(x2, y2)
    dxy1 = xy1[2:end, :] .- xy1[1:end-1, :]
    dxy2 = xy2[2:end, :] .- xy2[1:end-1, :]

    # Determine the combinations of i and j where the rectangle enclosing the
    # i'th line segment of curve 1 overlaps with the rectangle enclosing the
    # j'th line segment of curve 2.
    minx1 = min.(x1[1:end-1], x1[2:end]); maxx1 = max.(x1[1:end-1], x1[2:end])
    miny1 = min.(y1[1:end-1], y1[2:end]); maxy1 = max.(y1[1:end-1], y1[2:end])
    minx2 = min.(x2[1:end-1], x2[2:end]); maxx2 = max.(x2[1:end-1], x2[2:end])
    miny2 = min.(y2[1:end-1], y2[2:end]); maxy2 = max.(y2[1:end-1], y2[2:end])
    C = (minx1 .<= transpose(maxx2)) .& (maxx1 .>= transpose(minx2)) .&
        (miny1 .<= transpose(maxy2)) .& (maxy1 .>= transpose(miny2))
    ij = findall(C)
    i = Int[c[1] for c in ij]
    j = Int[c[2] for c in ij]

    # Find segments pairs which have at least one vertex = NaN and remove
    # them.
    if self_intersect
        remove = [isnan(sum(dxy1[i[k], :] .+ dxy2[j[k], :])) || j[k] <= i[k] + 1
                  for k in 1:length(i)]
    else
        remove = [isnan(sum(dxy1[i[k], :] .+ dxy2[j[k], :])) for k in 1:length(i)]
    end
    keep = .!remove
    i = i[keep]
    j = j[keep]

    # Initialize matrices.
    n = length(i)
    T = zeros(4, n)
    overlap = falses(n)
    for k in 1:n
        AA = zeros(4, 4)
        AA[1, 3] = -1; AA[2, 3] = -1
        AA[3, 4] = -1; AA[4, 4] = -1
        AA[1, 1] = dxy1[i[k], 1]; AA[3, 1] = dxy1[i[k], 2]
        AA[2, 2] = dxy2[j[k], 1]; AA[4, 2] = dxy2[j[k], 2]
        Bk = -[x1[i[k]], x2[j[k]], y1[i[k]], y2[j[k]]]
        Fl = lu(AA; check = false)
        if issuccess(Fl)
            T[:, k] = Fl \ Bk
        else
            # Singular: force in_range(k) to be false, and determine if
            # these segments overlap or are just parallel.
            T[1, k] = NaN
            M = vcat(transpose(dxy1[i[k], :]), transpose(xy2[j[k], :] .- xy1[i[k], :]))
            overlap[k] = _c2v_rcond(M) < eps()
        end
    end
    # Find where t1 and t2 are between 0 and 1 and return the corresponding
    # x0 and y0 values.
    in_range = (T[1, :] .>= 0) .& (T[2, :] .>= 0) .& (T[1, :] .<= 1) .& (T[2, :] .<= 1)
    # For overlapping segment pairs the algorithm will return an
    # intersection point that is at the center of the overlapping region.
    if any(overlap)
        ia = i[overlap]
        ja = j[overlap]
        # set x0 and y0 to middle of overlapping region.
        T[3, overlap] = (max.(min.(x1[ia], x1[ia.+1]), min.(x2[ja], x2[ja.+1])) .+
                         min.(max.(x1[ia], x1[ia.+1]), max.(x2[ja], x2[ja.+1]))) ./ 2
        T[4, overlap] = (max.(min.(y1[ia], y1[ia.+1]), min.(y2[ja], y2[ja.+1])) .+
                         min.(max.(y1[ia], y1[ia.+1]), max.(y2[ja], y2[ja.+1]))) ./ 2
        selected = in_range .| overlap
    else
        selected = in_range
    end
    xy0 = permutedims(T[3:4, selected])

    # Remove duplicate intersection points (MATLAB unique(xy0, 'rows')).
    xy0 = _c2v_uniquerows(xy0)
    return xy0[:, 1], xy0[:, 2]
end

# MATLAB rcond (1-norm reciprocal condition number) of a small matrix.
function _c2v_rcond(M::AbstractMatrix)
    Fl = lu(M; check = false)
    issuccess(Fl) || return 0.0
    return 1 / (opnorm(M, 1) * opnorm(inv(Fl), 1))
end

# MATLAB unique(A, 'rows'): sorted unique rows.
function _c2v_uniquerows(A::AbstractMatrix)
    size(A, 1) <= 1 && return Matrix(A)
    rows = [A[k, :] for k in 1:size(A, 1)]
    p = sortperm(rows; lt = (a, b) -> _c2v_rowlt(a, b))
    out = Vector{Vector{Float64}}()
    for k in p
        if isempty(out) || !isequal(out[end], rows[k])
            push!(out, rows[k])
        end
    end
    return permutedims(reduce(hcat, out))
end
function _c2v_rowlt(a, b)
    for c in 1:length(a)
        a[c] < b[c] && return true
        a[c] > b[c] && return false
    end
    return false
end
