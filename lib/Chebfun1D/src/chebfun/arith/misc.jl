# Port of @chebfun/nchoosek.m and nextpow2.m.

"""
    nchoosek(F, G, pref=chebfunpref())

Port of @chebfun/nchoosek.m: the binomial coefficient of the chebfuns `F` and
`G`, `gamma(F+1) ./ (gamma(G+1) .* gamma(F-G+1))`.
"""
nchoosek(F::AbstractChebfun, G::AbstractChebfun, args...) =
    compose(F, (f, g) -> mgamma(f + 1) / (mgamma(g + 1) * mgamma(f - g + 1)), G, args...)

"""
    nextpow2(f, pref=chebfunpref())

Port of @chebfun/nextpow2.m: `nextpow2` of a real chebfun (the piecewise
constant chebfun `ceil(log2(abs(f)))`).  Breakpoints are introduced where
`abs(f)` crosses powers of 2.
"""
function nextpow2(f::AbstractChebfun, pref = nothing)
    if isempty(f)
        return f
    elseif !isreal(f)
        cheb_error("CHEBFUN:CHEBFUN:nextpow2:complex", "Input to NEXTPOW() must be real.")
    end
    pref = _arith_pref(pref)
    absf = abs(f)
    mm = _minandmax_global(absf)[1]
    pows = 2.0 .^ (nextpow2(minimum(mm[1, :])):nextpow2(maximum(mm[2, :])))
    r = collect(Float64, f.domain)
    for k in eachindex(pows)
        rk = roots(minus(absf, pows[k]))
        r = [r; vec(rk)]
    end
    r = munique(r)
    r = r[.!isnan.(r)]
    f = addBreaks(f, r)
    pref.extrapolate = true
    g = compose(f, nextpow2, nothing, pref)
    return merge(g)
end
