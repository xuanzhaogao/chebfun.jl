# ---------------------------------------------------------- plotting data ----
# The graphical methods quiver and quiver3: these functions return the data
# that MATLAB would plot (an MStruct) instead of drawing (cf. quiverData for
# CHEBFUN2V objects).

"""
    data = quiverData(F::SphereFunv)
    data = quiver3Data(F::SphereFunv)

Data of QUIVER(F) / QUIVER3(F) for a SPHEREFUNV (port of the data part of
@spherefunv/quiver.m and quiver3.m): the arrows are at the 2562 icosahedral
nodes (4 levels of bisection of the icosahedron, `getIcosNodes(4, 0)`).  An
MStruct with fields `x`, `y`, `z` (the nodes), `u`, `v`, `w` (the components
of F there), `color` ("k") and the background sphere that MATLAB draws when
the plot is not held: `sphereX`, `sphereY`, `sphereZ` (0.99 times the unit
sphere on a 102 x 102 longitude/latitude grid, MATLAB's `sphere(101)`) and
`sphereColor`.  An empty F gives an empty MStruct.
"""
function quiverData(F::SphereFunv)
    # Empty check:
    isempty(F) && return MStruct()

    # Generate a unit sphere (plotted slightly smaller than the unit sphere).
    XX, YY, ZZ = _spherefunv_sphere(101)
    clr = [255, 255, 204] ./ 255
    scl = 0.99

    # Plot vectors at the Icosahedral nodes, which are well separated and
    # make the vector field stand out much better.
    x, _ = _spherefunv_getIcosNodes(4, 0)

    # Evaluate the components of the field.
    fxv = feval(F.components[1], x[:, 1], x[:, 2], x[:, 3])
    fyv = feval(F.components[2], x[:, 1], x[:, 2], x[:, 3])
    fzv = feval(F.components[3], x[:, 1], x[:, 2], x[:, 3])

    return MStruct(x = x[:, 1], y = x[:, 2], z = x[:, 3], u = fxv, v = fyv, w = fzv,
                   color = "k", sphereX = scl .* XX, sphereY = scl .* YY,
                   sphereZ = scl .* ZZ, sphereColor = clr)
end
quiver3Data(F::SphereFunv) = quiverData(F)

# MATLAB's built-in SPHERE(n) (clean-room, from its documented behaviour): the
# (n+1) x (n+1) coordinate matrices of the unit sphere on a grid of n+1
# equally spaced azimuths in [-pi, pi] (columns) and elevations in
# [-pi/2, pi/2] (rows).
function _spherefunv_sphere(n::Integer)
    theta = [-pi + 2 * pi * j / n for j in 0:n]
    phi = [-pi / 2 + pi * i / n for i in 0:n]
    X = cos.(phi) * transpose(cos.(theta))
    Y = cos.(phi) * transpose(sin.(theta))
    Z = sin.(phi) * ones(1, n + 1)
    return X, Y, Z
end

# MATLAB [C, ~, ic] = unique(A, 'rows'): the sorted unique rows of A and the
# index of each row of A in C.
function _spherefunv_uniquerows(A::AbstractMatrix)
    nr = size(A, 1)
    p = sortperm(1:nr; lt = (i, j) -> isless(view(A, i, :), view(A, j, :)))
    C = similar(A, 0, size(A, 2))
    ic = zeros(Int, nr)
    keep = Int[]
    for (k, i) in enumerate(p)
        if k == 1 || view(A, i, :) != view(A, p[k-1], :)
            push!(keep, i)
        end
        ic[i] = length(keep)
    end
    return A[keep, :], ic
end

# Normalize the rows of x (project the nodes to the sphere), as MATLAB's
# bsxfun(@rdivide, x, sqrt(sum(x.^2, 2))).
function _spherefunv_rownormalize(x::AbstractMatrix)
    x_l2 = [sqrt(x[i, 1]^2 + x[i, 2]^2 + x[i, 3]^2) for i in 1:size(x, 1)]
    return x ./ x_l2
end

# The triangular faces of the convex hull of points on the unit sphere,
# oriented counterclockwise seen from outside (the role of MATLAB's
# `freeBoundary(triangulation(delaunay(x), x))`; clean-room).  Brute force:
# a triple of points is a face if all other points lie on the inner side of
# its plane.  (Fine for the small node sets used here; points in degenerate
# position, four on a face plane, are not handled.)
function _spherefunv_hullfaces(x::AbstractMatrix)
    N = size(x, 1)
    tri = Vector{Int}[]
    tol = 1e-12
    for i in 1:N-2, j in i+1:N-1, k in j+1:N
        a = x[i, :]
        nrm = LinearAlgebra.cross(x[j, :] - a, x[k, :] - a)
        s = [LinearAlgebra.dot(x[l, :] - a, nrm) for l in 1:N]
        if all(<=(tol), s)
            push!(tri, LinearAlgebra.dot(nrm, a) > 0 ? [i, j, k] : [i, k, j])
        elseif all(>=(-tol), s)
            push!(tri, LinearAlgebra.dot(nrm, a) > 0 ? [i, k, j] : [i, j, k])
        end
    end
    return permutedims(reduce(hcat, tri))
end

# The 20 faces of the icosahedron with vertices x (the triples of vertices at
# mutual edge distance), oriented counterclockwise seen from outside.  (MATLAB
# gets them from delaunay/freeBoundary; the face order may differ, which does
# not change the refined node sets: each refinement sorts its new nodes.)
function _spherefunv_icosfaces(x::AbstractMatrix)
    N = size(x, 1)
    d = [LinearAlgebra.norm(x[i, :] - x[j, :]) for i in 1:N, j in 1:N]
    edge = minimum(d[i, j] for i in 1:N, j in 1:N if i != j)
    isedge(i, j) = abs(d[i, j] - edge) <= 1e-8 * edge
    tri = Vector{Int}[]
    for i in 1:N-2, j in i+1:N-1, k in j+1:N
        if isedge(i, j) && isedge(j, k) && isedge(i, k)
            nrm = LinearAlgebra.cross(x[j, :] - x[i, :], x[k, :] - x[i, :])
            push!(tri, LinearAlgebra.dot(nrm, x[i, :]) > 0 ? [i, j, k] : [i, k, j])
        end
    end
    return permutedims(reduce(hcat, tri))
end

"""
    x, tri = _spherefunv_getIcosNodes(k, type)

Icosahedral node sets on the unit sphere (port of the local function
getIcosNodes of @spherefunv/quiver.m, by Grady Wright).  `type = 0`: k
levels of bisection of the 20 spherical triangles of the icosahedron,
`N = 10*4^k + 2` nodes.  `type = 1`: the first level trisects the edges,
`N = 10*3^2*4^k + 2` nodes.  `tri` is a triangulation of the nodes.

The node order is that of MATLAB (the 12 icosahedron vertices, then at
each level the new nodes in sorted order); the triangle order may differ.
(The type 1 branch fails in MATLAB, which calls a nonexistent
`triangulate`; the evident intent, the triangulation of the new nodes, is
ported.)
"""
function _spherefunv_getIcosNodes(k::Integer, type::Integer)
    # Here are the nodes for the base icosahedron
    p = (1 + sqrt(5)) / 2
    x = [0.0 p 1; 0 -p 1; 0 p -1; 0 -p -1; 1 0 p; -1 0 p;
         1 0 -p; -1 0 -p; p 1 0; -p 1 0; p -1 0; -p -1 0]

    # Scale nodes so that they are on the surface of the sphere.
    x = _spherefunv_rownormalize(x)

    # Triangulate the points
    tri = _spherefunv_icosfaces(x)

    if type == 0 && k == 0
        return x, tri
    end

    if type == 1
        x, tri = _spherefunv_trisectTri(x, tri)
        if k == 0
            return x, tri
        end
    end

    # Now just bisect the triangles.
    for i in 1:k
        x, tri = _spherefunv_bisectTri(x, tri)
    end
    return x, tri
end

# Subdivide a triangular mesh using triangular trisection (port of the local
# function trisectTri of @spherefunv/quiver.m).
function _spherefunv_trisectTri(x, tri)
    nt = size(tri, 1)
    v1 = zeros(2 * nt, 3)
    v2 = zeros(2 * nt, 3)
    v3 = zeros(2 * nt, 3)
    k = 1
    for j in 1:nt
        v1[k:k+1, :] = _spherefunv_trisectEdge(x[tri[j, 1], :], x[tri[j, 2], :])
        v2[k:k+1, :] = _spherefunv_trisectEdge(x[tri[j, 2], :], x[tri[j, 3], :])
        v3[k:k+1, :] = _spherefunv_trisectEdge(x[tri[j, 3], :], x[tri[j, 1], :])
        k = k + 2
    end
    v = [v1; v2; v3]

    # Add the circumcenter of the original triangle to the list.
    v = [v; _spherefunv_circumcenterSphTri(tri, x)]
    v = [x; v]

    # Remove repeating vertices.
    x, _ = _spherefunv_uniquerows(v)

    # Project the nodes to the sphere.
    x = _spherefunv_rownormalize(x)

    # Triangulate the new nodes.
    tri = _spherefunv_hullfaces(x)
    return x, tri
end

# Subdivide a triangular mesh using triangular bisection (port of the local
# function bisectTri of @spherefunv/quiver.m).
function _spherefunv_bisectTri(x, tri)
    # Number of vertices:
    Nx = size(x, 1)

    # Number of triangles:
    Nt = size(tri, 1)

    # Bisect each edge:
    v1 = (x[tri[:, 1], :] + x[tri[:, 2], :]) / 2
    v2 = (x[tri[:, 2], :] + x[tri[:, 3], :]) / 2
    v3 = (x[tri[:, 3], :] + x[tri[:, 1], :]) / 2
    v = [v1; v2; v3]

    # Remove repeating vertices:
    v, idx = _spherefunv_uniquerows(v)

    # Assign indices to the new triangle vertices:
    v1 = Nx .+ idx[1:Nt]
    v2 = Nx .+ idx[(Nt+1):2*Nt]
    v3 = Nx .+ idx[(2*Nt+1):3*Nt]

    # Define new triangles:
    t1 = [tri[:, 1] v1 v3]
    t2 = [tri[:, 2] v2 v1]
    t3 = [tri[:, 3] v3 v2]
    t4 = [v1 v2 v3]

    # New vertices and triangles:
    x = [x; v]
    x = _spherefunv_rownormalize(x)  # Project the nodes to the sphere.
    tri = [t1; t2; t3; t4]
    return x, tri
end

# Trisect the great circle arc joining two points on the sphere (port of the
# local function trisectEdge of @spherefunv/quiver.m): a 2 x 3 matrix, the
# points at 1/3 and 2/3 of the distance from x1 to x2.
function _spherefunv_trisectEdge(x1, x2)
    dp = LinearAlgebra.dot(x1, x2)
    alp = 1 / 3 * macos(dp)
    denom = dp^2 - 1
    c1 = (dp * cos(2 * alp) - cos(alp)) / denom
    c2 = (dp * cos(alp) - cos(2 * alp)) / denom
    return [transpose(x1 * c1 + x2 * c2); transpose(x2 * c1 + x1 * c2)]
end

# Circumcenters of the spherical triangles tri with vertices nodes,
# projected to the sphere (port of the local function circumcenterSphTri of
# @spherefunv/quiver.m).
function _spherefunv_circumcenterSphTri(tri, nodes)
    x = nodes[:, 1]
    y = nodes[:, 2]
    z = nodes[:, 3]
    t1 = tri[:, 1]
    t2 = tri[:, 2]
    t3 = tri[:, 3]

    # For each point, compute the distances between each of the vertices.
    rd2_1 = 2 .* (1 .- (x[t1] .* x[t2] .+ y[t1] .* y[t2] .+ z[t1] .* z[t2]))
    rd2_2 = 2 .* (1 .- (x[t2] .* x[t3] .+ y[t2] .* y[t3] .+ z[t2] .* z[t3]))
    rd2_3 = 2 .* (1 .- (x[t1] .* x[t3] .+ y[t1] .* y[t3] .+ z[t1] .* z[t3]))

    rowdot(A, B) = vec(sum(A .* B; dims = 2))
    rowcross(A, B) = hcat(A[:, 2] .* B[:, 3] .- A[:, 3] .* B[:, 2],
                          A[:, 3] .* B[:, 1] .- A[:, 1] .* B[:, 3],
                          A[:, 1] .* B[:, 2] .- A[:, 2] .* B[:, 1])
    N1 = nodes[t1, :]
    N2 = nodes[t2, :]
    N3 = nodes[t3, :]

    alpha = rd2_2 .* rowdot(N1 - N2, N1 - N3)
    denom = 2 .* vec(sum(rowcross(N1 - N2, N2 - N3) .^ 2; dims = 2))
    alpha = alpha ./ denom

    beta = rd2_3 .* rowdot(N2 - N1, N2 - N3)
    beta = beta ./ denom

    gamma = rd2_1 .* rowdot(N3 - N1, N3 - N2)
    gamma = gamma ./ denom

    xc = alpha .* N1 .+ beta .* N2 .+ gamma .* N3

    # Project onto the sphere.
    return _spherefunv_rownormalize(xc)
end
