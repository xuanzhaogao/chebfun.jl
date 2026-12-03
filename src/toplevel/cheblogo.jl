"""
    ax = cheblogo()   /   f = cheblogo(; nargout=1)

Port of cheblogo.m. With `nargout=1`, return the Chebfun logo as a CHEBFUN
of the Chebyshev polynomial `T_10` on `[-1, 0.957]`. Load CairoMakie.jl to use the
default drawing form, which returns `ChebAxes` with the curve, its shadow,
and the letters of "chebfun" at Chebyshev extrema.
"""
function cheblogo(; nargout::Int = 0)
    f = chebpoly(10)
    dom = [-1, 0.957]
    f = restrict(f, dom)
    nargout > 0 && return f
    applicable(_cheblogo_plot, f) || throw(ArgumentError("Load CairoMakie.jl to enable cheblogo plotting."))
    return _cheblogo_plot(f)
end

function _cheblogo_plot end
