"""
    y, Fs = sound(f)   /   sound(f, Fs)

Port of @chebfun/sound.m: MATLAB plays the CHEBFUN `f` as a sound, sampled at
`(b-a)*8192` equispaced points of its domain `[a, b]`.  Julia has no built-in
audio player: the samples `y` and the sampling rate `Fs` (8192 unless given)
are returned instead.
"""
function sound(f::AbstractChebfun, varargin...)
    if numColumns(f) > 1
        cheb_error("CHEBFUN:CHEBFUN:sound:quasi",
                   "CHEBFUN/SOUND() is not defined for array-valued CHEBFUN objects")
    end
    if isempty(f)
        f = chebfun(0)
    end
    d = domain(f)
    a = d[1]
    b = d[end]
    Fs = 8192
    n = (b - a) * Fs
    x = linspace(a, b, floor(Int, n))
    y = vec(feval(f, x))
    if length(varargin) > 0
        return y, varargin[1]
    else
        return y, Fs
    end
end
