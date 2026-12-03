# ------------------------------------------------------- plotting data ------
"""
    xx, yy, zz, vals1, vals2, vals3 = quiver3Data(F::ChebFun3v)

Data part of @chebfun3v/quiver3.m: the 7 x 7 x 7 grid and the values of the
three components on it (no graphics).
"""
function quiver3Data(F::ChebFun3v, varargin...)
    numpts = 7
    isempty(F) && return nothing
    nF = F.nComponents
    if nF == 2
        cheb_error("CHEBFUN:CHEBFUN3V:quiver3:badInputs1", "Needs three CHEBFUN3 objects.")
    end
    dom = F.components[1].domain
    x = linspace(dom[1], dom[2], numpts)
    y = linspace(dom[3], dom[4], numpts)
    z = linspace(dom[5], dom[6], numpts)
    xx, yy, zz = _c3ndgrid(x, y, z)
    vals1 = feval(F.components[1], xx, yy, zz)
    vals2 = feval(F.components[2], xx, yy, zz)
    vals3 = feval(F.components[3], xx, yy, zz)
    return xx, yy, zz, vals1, vals2, vals3
end
