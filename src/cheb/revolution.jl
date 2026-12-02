# Port of +cheb/revolution.m.

"""
    result = cheb.revolution(f)
    SA, V, zC, I = cheb.revolution(f; nargout=4)

Given the nonnegative ChebFun radius `f` of a surface of revolution, return
its surface area, enclosed volume, axial centroid coordinate, and moment of
inertia as fields `surfaceArea`, `volume`, `centroidZ`, and
`momentOfInertia`. With `nargout > 1`, return the quantities as a tuple.
"""
function revolution(f; nargout::Int = 1)
    if minimum(f) < -1e-15
        cheb_error("Radius of the revolved surface must be nonnegative.")
    end

    z = chebfun(z -> z, domain(f))
    SA = 2*pi*sum(f.*sqrt(1 + abs(diff(f)).^2))
    V = pi*sum(f.^2)
    zC = pi/V*sum(z.*f.^2)
    I = pi/2*sum(f.^4)

    return nargout > 1 ? (SA, V, zC, I) :
        MStruct(surfaceArea=SA, volume=V, centroidZ=zC, momentOfInertia=I)
end
