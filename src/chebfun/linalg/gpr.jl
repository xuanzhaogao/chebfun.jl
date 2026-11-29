# Port of the top-level gpr.m (Gaussian process regression).

"""
    f = gpr(x, y, options...)
    f, fvar = gpr(x, y, options...; nargout = 2)
    f, fvar, samples = gpr(x, y, "samples", N, options...; nargout = 3)

Gaussian process regression (port of gpr.m).  Returns a CHEBFUN `f` defined
on `[min(x), max(x)]` representing the posterior mean of a Gaussian process
with prior mean 0 and squared exponential kernel

    k(x,x') = SIGMA^2*exp(-1/(2*L^2)*(x-x')^2).

The default signal variance is `SIGMA = max(abs(y))`.  `L` is chosen such that
it maximizes the log marginal likelihood (see eq. (2.30) from [1]).  `f`
matches `y` at `x`.

`fvar` (`nargout >= 2`) is a CHEBFUN representing an estimate of the variance
in the posterior.  With `"samples", N`, `nargout = 3` also returns `N`
independent samples from the posterior distribution, as the `N` columns of the
(array-valued) CHEBFUN `samples`.

Options:
* `"domain", DOM`: computes the results on the domain `DOM = [A, B]`.
* `"trig"`: uses a periodic version of the squared exponential kernel (see
  eq. (4.31) from [1]), `k(x,x') = SIGMA^2*exp(-2/L^2*sin(pi*(x-x')/P)^2)`,
  where `P` is the period length, corresponding to the size of the
  approximation domain.  If the domain is not specified, it is chosen to be
  `[min(x), max(x) + .1*(max(x)-min(x))]` to account for the fact that the
  `y` values might not be identical at `min(x)` and `max(x)`.
* `"sigma", SIGMA`: the signal variance of the kernel function.
* `"L", L`: the length scale parameter of the kernel function.
* `"noise", sigmaY`: the input is noisy i.i.d. with noise distribution
  N(0,sigmaY^2).  The kernel function takes this into account by updating its
  values at the sample points: `k'(x,x') = k(x,x') + sigmaY^2*delta_xx'` (see
  eq. (2.20) from [1]).

Reference:
[1] C. E. Rasmussen & C. K. I. Williams, "Gaussian Processes for Machine
Learning", MIT Press, 2006.
"""
function gpr(x, y, varargin...; nargout::Int = 1)
    x = Float64.(vec(collect(x)))
    y = vec(collect(y))
    y = Vector{promote_type(eltype(y), Float64)}(y)

    scalingFactor = 1.0
    sigmaGiven = false

    for k in 1:length(varargin)
        if _gpr_strcmpi("sigma", varargin[k])
            sigmaGiven = true
        end
    end

    if !isempty(y) && !sigmaGiven
        scalingFactor = maximum(abs.(y))
    end

    yn = y ./ scalingFactor

    opts = _gpr_parseInputs(x, yn, varargin...)
    if !opts.sigmaGiven
        opts.sigma = scalingFactor
    end

    # Construct the kernel matrix corresponding to x.  For the moment, we
    # assume a Gaussian squared exponential kernel. (see for instance eq.
    # (2.31) from [1])

    local v, Kss, sampleSize, xSample
    if !isempty(x)

        n = length(x)
        r = repeat(x, 1, n) .- repeat(permutedims(x), n, 1)
        if mtrue(opts.trig)
            K = opts.sigma^2 .* exp.(-2 / (opts.lenScale^2) .*
                    sin.(pi / (opts.dom[end] - opts.dom[1]) .* r) .^ 2) .+
                    opts.sigmaY^2 .* eye(n)
        else
            K = (opts.sigma^2) .* exp.(-1 / (2 * opts.lenScale^2) .* r .^ 2) .+
                opts.sigmaY^2 .* eye(n)
        end
        # compute the Cholesky decomposition of K
        if opts.sigmaY == 0
            L = _gpr_chollower(K .+ 1e-15 * scalingFactor^2 * n .* eye(n))
        else
            L = _gpr_chollower(K .+ opts.sigmaY^2 .* eye(n))
        end
        # coefficients of the radial basis function expansion of the mean
        alpha = L' \ (L \ y)

        # construct a Chebfun approximation for the posterior distribution mean
        if mtrue(opts.trig) && !mtrue(opts.sigmaY)
            f = chebfun(VecOp(z -> _gpr_mean(alpha, x, z, opts)), opts.dom, "trig",
                        "eps", 1e-12, "splitting", "on")
        else
            f = chebfun(VecOp(z -> _gpr_mean(alpha, x, z, opts)), opts.dom,
                        "eps", 1e-12, "splitting", "on")
        end

        # compute the predictive variance based on a large sample set
        sampleSize = min(20 * n, 2000)
        xSample = chebpts(sampleSize, opts.dom)
        # check if we need to add the noise term in the covariance matrix
        inX = ismember(xSample, x)
        # construct the input matrices
        rx = repeat(xSample, 1, n) .- repeat(permutedims(x), sampleSize, 1)
        rxs = repeat(xSample, 1, sampleSize) .- repeat(permutedims(xSample), sampleSize, 1)

        if mtrue(opts.trig)
            Ks = opts.sigma^2 .* exp.(-2 / (opts.lenScale^2) .*
                     sin.(pi / (opts.dom[end] - opts.dom[1]) .* rx) .^ 2) .+
                 opts.sigmaY^2 .* (rx .== 0)

            Kss = opts.sigma^2 .* exp.(-2 / (opts.lenScale^2) .*
                      sin.(pi / (opts.dom[end] - opts.dom[1]) .* rxs) .^ 2) .+
                  opts.sigmaY^2 .* diagm(Float64.(inX))
        else
            Ks = opts.sigma^2 .* exp.(-1 / (2 * opts.lenScale^2) .* rx .^ 2) .+
                 opts.sigmaY^2 .* (rx .== 0)

            Kss = opts.sigma^2 .* exp.(-1 / (2 * opts.lenScale^2) .* rxs .^ 2) .+
                  opts.sigmaY^2 .* diagm(Float64.(inX))
        end

        v = L \ Matrix(Ks')

        fvar = diag(Kss .- v' * v)
        fvar = chebfun(fvar, opts.dom)

    else # no data points given

        # we are assuming a zero mean on the prior
        f = chebfun(0, opts.dom)

        fvar = chebfun(opts.sigma^2, opts.dom)
    end
    fvar = simplify(fvar)

    # Take samples from the posterior and construct Chebfun representations
    # of them.  For the moment, just sample at a large number of points and
    # construct Chebfun representations.

    if opts.samples > 0
        if !isempty(x)
            n = length(x)
            Ls = _gpr_chollower(Kss .- v' * v .+ 1e-12 * scalingFactor^2 * n .* eye(sampleSize))

            fSample = repeat(_linalg_mat(feval(f, xSample)), 1, opts.samples) .+
                      Ls * randn(sampleSize, opts.samples)

            fSample = chebfun(fSample, opts.dom)
        else
            sampleSize = 1000
            if mtrue(opts.trig)
                xSample = linspace(opts.dom[1], opts.dom[end], sampleSize)
                rxs = repeat(xSample, 1, sampleSize) .- repeat(permutedims(xSample), sampleSize, 1)
                # (MATLAB refers to the non-existent field opts.sigmaf here.)
                Kss = opts.sigmaf^2 .* exp.(-2 / (opts.lenScale^2) .*
                          sin.(pi / (opts.dom[end] - opts.dom[1]) .* rxs) .^ 2)

                Ls = _gpr_chollower(Kss .+ 1e-12 * scalingFactor^2 .* eye(sampleSize))
            else
                xSample = chebpts(sampleSize, opts.dom)
                rxs = repeat(xSample, 1, sampleSize) .- repeat(permutedims(xSample), sampleSize, 1)
                Kss = (opts.sigmaf^2) .* exp.(-1 / (2 * opts.lenScale^2) .* rxs .^ 2)

                Ls = _gpr_chollower(Kss .+ 1e-12 * scalingFactor^2 .* eye(sampleSize))
            end

            fSample = repeat(_linalg_mat(feval(f, xSample)), 1, opts.samples) .+
                      Ls * randn(sampleSize, opts.samples)

            if mtrue(opts.trig)
                fSample = chebfun(fSample, opts.dom, "trig")
            else
                fSample = chebfun(fSample, opts.dom)
            end
        end
        nargout <= 1 && return f
        nargout == 2 && return f, fvar
        return f, fvar, fSample
    else
        nargout <= 1 && return f
        return f, fvar
    end
end

_gpr_strcmpi(s, v) = v isa Union{AbstractString,Symbol} && lowercase(String(v)) == lowercase(s)

# MATLAB chol(A, 'lower') (uses the lower triangle of A).
_gpr_chollower(A) = cholesky(Symmetric(A, :L)).L

function _gpr_parseInputs(x, y, varargin...)
    if length(x) != length(y)
        cheb_error("CHEBFUN:CHEBFUN:gpr:badInput",
                   "The number of points and data values must be equal.")
    end

    opts = MStruct()
    opts.samples = 0
    opts.sigma = 0.0
    opts.sigmaGiven = false
    opts.sigmaY = 0.0
    opts.lenScale = 0.0
    opts.dom = Float64[]
    opts.trig = 0

    args = collect(Any, varargin)
    for k in 1:length(args)
        if _gpr_strcmpi("trig", args[k])
            opts.trig = k
        end
    end

    if mtrue(opts.trig)
        deleteat!(args, opts.trig)
    end

    for k in 1:2:length(args)
        if _gpr_strcmpi("samples", args[k])
            opts.samples = Int(args[k+1])
        elseif _gpr_strcmpi("sigma", args[k])
            opts.sigmaGiven = true
            opts.sigma = float(args[k+1])
        elseif _gpr_strcmpi("L", args[k])
            opts.lenScale = float(args[k+1])
        elseif _gpr_strcmpi("domain", args[k])
            opts.dom = Float64.(vec(collect(args[k+1])))
        elseif _gpr_strcmpi("noise", args[k])
            opts.sigmaY = float(args[k+1])
        else
            cheb_error("CHEBFUN:CHEBFUN:gpr:badInput",
                       "Unrecognized sequence of input parameters.")
        end
    end

    if isempty(opts.dom) # domain not provided, default to [min(x) max(x)]
        if isempty(x)
            opts.dom = [-1.0, 1.0]
        elseif length(x) == 1
            opts.dom = [x[1] - 1, x[1] + 1]
        elseif mtrue(opts.trig)
            dif = (maximum(x) - minimum(x)) / 10
            opts.dom = [minimum(x), maximum(x) + dif]
        else
            opts.dom = [minimum(x), maximum(x)]
        end
    end

    # (MATLAB checks here whether the domain endpoints are among the data
    # points and periodicity is enforced; the check has no effect.)

    if !mtrue(opts.lenScale) # hyperparameters not specified
        n = length(x)
        if !opts.sigmaGiven
            opts.sigma = 1.0
        end
        # Construct a chebfun approximation of the log marginal likelihood
        # parametrized on the length scale.  Use the length scale maximizing
        # this function.
        domSize = opts.dom[end] - opts.dom[1]
        if mtrue(opts.trig)
            searchDom = [1 / (2 * n), 10.0]
        else
            searchDom = [1 / (2 * pi * n) * domSize, 10 / pi * domSize]
        end

        # heuristic for reducing the optimization domain for the max log
        # marginal likelihood estimation
        fdom1 = _gpr_logML(searchDom[1], x, y, opts)
        fdom2 = _gpr_logML(searchDom[2], x, y, opts)
        while fdom1 > fdom2 && searchDom[2] / searchDom[1] > 1 + 1e-4
            newBound = searchDom[1] + (searchDom[2] - searchDom[1]) / 10
            fdomnew = _gpr_logML(newBound, x, y, opts)
            if fdomnew > fdom1
                break
            else
                searchDom[2] = newBound
                fdom2 = fdomnew
            end
        end
        f = chebfun(VecOp(z -> _gpr_logML(z, x, y, opts)), searchDom,
                    "eps", 1e-6, "splitting", "on")
        _, opts.lenScale = findmax(f)
    end

    return opts
end

# Computes the mean function estimate of the GP (using a Gaussian squared
# exponential kernel) at the points xEval.  (MATLAB local function `mean`.)
function _gpr_mean(alpha, x, xEval, opts)
    n = length(x)
    xEval = vec(xEval)
    m = length(xEval)
    rx = repeat(xEval, 1, n) .- repeat(permutedims(x), m, 1)
    if mtrue(opts.trig)
        Kss = opts.sigma^2 .* exp.(-2 / (opts.lenScale^2) .*
                  sin.(pi / (opts.dom[end] - opts.dom[1]) .* rx) .^ 2) .+ opts.sigmaY .* (rx .== 0)
    else
        Kss = opts.sigma^2 .* exp.(-1 / (2 * opts.lenScale^2) .* rx .^ 2) .+
              opts.sigmaY .* (rx .== 0)
    end

    fxEval = Kss * alpha
    return fxEval
end

# Computes the log marginal likelihood estimate for a given array of
# hyperparameters (i.e., length scales).
function _gpr_logML(lenScale, x, y, opts)
    scalarIn = lenScale isa Number
    ls = scalarIn ? fill(float(lenScale), 1, 1) : _linalg_mat(lenScale)
    fxEval = similar(ls, Float64)
    r, c = size(ls)
    n = length(x)
    rx = repeat(x, 1, n) .- repeat(permutedims(x), n, 1)
    for i in 1:r
        for j in 1:c
            if mtrue(opts.trig)
                K = opts.sigma^2 .* exp.(-2 / (ls[i, j]^2) .*
                        sin.(pi / (opts.dom[end] - opts.dom[1]) .* rx) .^ 2)
            else
                K = opts.sigma^2 .* exp.(-1 / (2 * ls[i, j]^2) .* rx .^ 2)
            end

            # compute the Cholesky decomposition of K
            if opts.sigmaY != 0
                L = _gpr_chollower(K .+ opts.sigmaY^2 .* eye(n))
            else
                L = _gpr_chollower(K .+ 1e-15 * n * opts.sigma^2 .* eye(n))
            end
            alpha = L' \ (L \ y)
            # log marginal likelihood (see line 7 from Alg. 2.1 in [1])
            fxEval[i, j] = real(-0.5 * (y' * alpha) - sum(log.(diag(L))) - n / 2 * log(2 * pi))
        end
    end
    scalarIn && return fxEval[1, 1]
    return lenScale isa AbstractVector ? vec(fxEval) : fxEval
end
