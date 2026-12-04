# Port of @chebfun/remez.m (obsolete since May 2017; use minimax).

"""
    p = remez(f, m)
    p, err, status = remez(f, m; nargout=3)
    p, q, r, err, status = remez(f, m, n; nargout=5)

Port of @chebfun/remez.m: best polynomial or rational approximation for real
valued chebfuns.  Deprecated (a warning is issued): use `minimax` instead,
which this calls with the same arguments.  An odd number of inputs (not
counting `"silent"`) means the rational case.  With `nargout <= 1` only `p` is
returned.
"""
function remez(f::ChebFun, varargin...; nargout::Int = 1)
    cheb_warn("CHEBFUN:CHEBFUN:remez", " This command is deprecated. Use minimax instead.")
    polyOutput = _remez_detectType(f, varargin...)

    if polyOutput
        out = minimax(f, varargin...; nargout = 5)
        out = (out[1], out[2], out[3])
    else
        out = minimax(f, varargin...; nargout = 5)
    end
    nargout <= 1 && return out[1]
    return out
end

function _remez_detectType(f, varargin...)
    nargin = 1 + length(varargin)
    isSilent = 0
    for k in eachindex(varargin)
        if (varargin[k] isa AbstractString || varargin[k] isa Symbol) &&
           lowercase(String(varargin[k])) == "silent"
            isSilent = 1
        end
    end
    # Detect polynomial / rational approximation type.
    polyOutput = true
    if mod(nargin - isSilent, 2) == 1   # Odd number of inputs --> rational case.
        polyOutput = false
    end
    return polyOutput
end
