# Numerical and plotting preferences from @spinpref{,2,3,sphere}. Plot preferences
# are retained for compatibility with MATLAB callers.
# Copyright 2017 by The University of Oxford and The Chebfun Developers.

Base.copy(pref::SpinPreference) = shallowcopy(pref)

function _spinpref_setOptions!(pref::SpinPreference, args)
    iseven(length(args)) || throw(ArgumentError("SPIN preferences require name-value pairs."))
    for k in 1:2:length(args)
        setproperty!(pref, Symbol(args[k]), args[k + 1])
    end
    return pref
end

"""
    spinpref()
    spinpref(prop1, value1, prop2, value2, ...)

Create preferences for `spin`. Set `scheme` to an exponential integrator
(default `"etdrk4"`), `M` to the number of contour quadrature points (default
64), and `dealias` to `"on"` to apply the two-thirds rule (default `"off"`).
The plotting preferences `dataplot`, `iterplot`, `Nplot`, `plot`, and `Ylim`
are accepted. Time stepping runs with plotting off.
"""
function spinpref(args...)
    pref = SpinPref("real", "off", 20, 1024, "movie", "etdrk4", 64, Float64[])
    return _spinpref_setOptions!(pref, args)
end

"""
    spinpref2()
    spinpref2(prop1, value1, prop2, value2, ...)

Create preferences for `spin2`. The default scheme is `"etdrk4"`, with
`M = 32` contour quadrature points and `dealias = "off"`. Set `dealias` to
`"on"` to apply the two-thirds rule. The plotting preferences `Clim`,
`colormap`, `dataplot`, `iterplot`, `Nplot`, `plot`, and `view` are accepted.
Time stepping runs with plotting off.
"""
function spinpref2(args...)
    pref = SpinPref2("real", "off", 1, 128, "movie", "etdrk4",
                     Float64[], "parula", 32, [0.0, 90.0])
    return _spinpref_setOptions!(pref, args)
end

"""
    spinpref3()
    spinpref3(prop1, value1, prop2, value2, ...)

Create preferences for `spin3`. The default scheme is `"etdrk4"`, with
`M = 32` contour quadrature points and `dealias = "off"`. Set `dealias` to
`"on"` to apply the two-thirds rule. The plotting preferences `Clim`,
`colormap`, `dataplot`, `iterplot`, `Nplot`, `plot`, and `slices` are accepted.
Time stepping runs with plotting off.
"""
function spinpref3(args...)
    pref = SpinPref3("real", "off", 1, 64, "movie", "etdrk4",
                     Float64[], "parula", 32, Float64[])
    return _spinpref_setOptions!(pref, args)
end

"""
    spinprefsphere()
    spinprefsphere(prop1, value1, prop2, value2, ...)

Create preferences for `spinsphere`. An empty `scheme` selects an IMEX
scheme from the linear operator. Set `dealias` to `"on"` to apply the
two-thirds rule (default `"off"`). The plotting preferences `Clim`,
`colormap`, `dataplot`, `grid`, `iterplot`, `Nplot`, `plot`, and `view`
are accepted. Time stepping runs with plotting off.
"""
function spinprefsphere(args...)
    pref = SpinPrefSphere("real", "off", 1, 128, "movie", Float64[],
                          Float64[], "parula", "off", [-37.5, 30.0])
    return _spinpref_setOptions!(pref, args)
end
