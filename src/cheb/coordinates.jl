# Ports of +cheb/x.m, xy.m, xyz.m, xydisk.m, and xyzsphere.m.

"""
    x = cheb.x()

Return the identity ChebFun on `[-1, 1]`.
"""
x() = chebfun(x -> x)

"""
    x, y = cheb.xy()

Return the two coordinate ChebFun2 objects on `[-1, 1]^2`.
"""
function xy()
    x = chebfun2((x, y) -> x)
    y = chebfun2((x, y) -> y)
    return x, y
end

"""
    x, y, z = cheb.xyz()

Return the three coordinate ChebFun3 objects on `[-1, 1]^3`.
"""
function xyz()
    x = chebfun3((x, y, z) -> x)
    y = chebfun3((x, y, z) -> y)
    z = chebfun3((x, y, z) -> z)
    return x, y, z
end

"""
    x, y = cheb.xydisk()

Return the two Cartesian coordinate DiskFun objects on the unit disk.
"""
function xydisk()
    x = diskfun((x, y) -> x)
    y = diskfun((x, y) -> y)
    return x, y
end

"""
    x, y, z = cheb.xyzsphere()

Return the three Cartesian coordinate SphereFun objects on the unit sphere.
"""
function xyzsphere()
    x = Chebfun.spherefun((x, y, z) -> x)
    y = Chebfun.spherefun((x, y, z) -> y)
    z = Chebfun.spherefun((x, y, z) -> z)
    return x, y, z
end
