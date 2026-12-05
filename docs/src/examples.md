# Examples

Each example runs on its own with Chebfun and CairoMakie installed. The
[numerical guide](usage.md) describes the options used below.

## Runge function

```julia
using Chebfun
import CairoMakie as CM

f = chebfun(x -> 1 / (1 + 25x^2))
c = abs.(vec(chebcoeffs(f)))
k = findall(>(0), c) .- 1

fig = CM.Figure(size=(820, 310))
ax = CM.Axis(fig[1, 1]; title="Runge function", xlabel="x", ylabel="f(x)")
CM.lines!(ax, f)
ax = CM.Axis(fig[1, 2]; title="Chebyshev coefficients", xlabel="Degree",
             ylabel="Magnitude", yscale=log10)
CM.scatter!(ax, k, c[k .+ 1]; markersize=5)
fig
```

![Runge function and its decreasing Chebyshev coefficient magnitudes on a log scale](assets/runge.png)

The nonzero even coefficients decay approximately geometrically. The
odd coefficients vanish by symmetry, up to rounding.

## Roots and extrema

```julia
using Chebfun
import CairoMakie as CM

f = chebfun(x -> exp(-x^2) * sin(8x), [-2, 2])
r = roots(f)
c = roots(diff(f))

fig, ax, _ = CM.lines(f; axis=(; xlabel="x", ylabel="f(x)"))
CM.hlines!(ax, [0.0]; color=:gray, linestyle=:dash)
CM.scatter!(ax, r, f(r); color=:darkorange, label="Roots")
CM.scatter!(ax, c, f(c); color=:seagreen, marker=:diamond, label="Stationary points")
CM.axislegend(ax; position=:rt)
fig
```

![A damped sinusoid marked at its zeros and at the peaks and troughs](assets/roots-extrema.png)

Roots of `f` locate the zero crossings. Roots of `diff(f)` locate
the interior peaks and troughs of this function.

## Boundary value problem

```julia
using Chebfun
import CairoMakie as CM

N = chebop(u -> diff(u, 2), [-1, 1], "dirichlet")
u = N \ (-2)
x = range(-1, 1; length=9)

fig, ax, _ = CM.lines(u; axis=(; xlabel="x", ylabel="u(x)"), label="Chebop")
CM.scatter!(ax, x, 1 .- x.^2; color=:darkorange, label="Exact")
CM.axislegend(ax; position=:rt)
fig
```

![The parabolic Chebop solution lies on top of nine exact solution markers](assets/boundary-value.png)

For ``u''=-2`` with ``u(-1)=u(1)=0``, the computed solution passes through
the reference values of ``1-x^2``.

## Dirichlet eigenfunctions

```julia
using Chebfun, LinearAlgebra
import CairoMakie as CM

N = chebop(u -> -diff(u, 2), [0, pi], "dirichlet")
V, D = eigs(N, 3, 0.0; nargout=2)
λ = real.(diag(D))

fig = CM.Figure()
ax = CM.Axis(fig[1, 1]; xlabel="x", ylabel="Eigenfunction")
colors = (:steelblue, :darkorange, :seagreen)
for (i, k) in enumerate(sortperm(λ))
    v = real(V[1, k])
    v = v * sign(diff(v)(0.0))
    CM.lines!(ax, v; color=colors[i], label="λ ≈ $(round(Int, λ[k]))")
end
CM.axislegend(ax; position=:rt)
fig
```

![The three lowest modes of the Dirichlet Laplacian on the interval from zero to pi](assets/eigenfunctions.png)

The first three eigenvalues of ``-u''`` on ``[0,\pi]`` with zero boundary
values are 1, 4, and 9. The numerical eigenfunctions have the shapes
of ``\sin(x)``, ``\sin(2x)``, and ``\sin(3x)``.

## Surface and zero contour

```julia
using Chebfun
import CairoMakie as CM

f = chebfun2((x, y) -> x^2 + 2y^2 - 0.5)

fig = CM.Figure(size=(820, 360))
ax3 = CM.Axis3(fig[1, 1]; title="Surface", xlabel="x", ylabel="y", zlabel="f(x, y)",
               protrusions=(60, 30, 30, 30))
CM.surface!(ax3, f; colormap=:viridis)
ax = CM.Axis(fig[1, 2]; title="Zero contour", xlabel="x", ylabel="y",
             aspect=CM.DataAspect())
CM.contour!(ax, f; levels=[0.0], color=:steelblue, linewidth=2.5)
CM.limits!(ax, -1, 1, -1, 1)
fig
```

![A bowl-shaped surface and the ellipse where its height is zero](assets/surface-contour.png)

The zero contour is the ellipse ``x^2+2y^2=1/2``. The surface rises
outside this ellipse and falls below zero inside it.

## A function on the sphere

```julia
using Chebfun
import CairoMakie as CM

f = spherefun((x, y, z) -> z)
fig = CM.Figure(size=(580, 370))
ax = CM.Axis3(fig[1, 1]; aspect=:data, azimuth=0.9, elevation=0.35)
CM.hidedecorations!(ax)
CM.hidespines!(ax)
CM.surface!(ax, f; colormap=:cividis, colorrange=(-1, 1))
CM.Colorbar(fig[1, 2]; colormap=:cividis, limits=(-1, 1), label="z")
fig
```

![The unit sphere colored by height, from negative at the south pole to positive at the north pole](assets/sphere.png)

The color gives the height ``z`` at each point on the unit sphere. The
integral `sum2(f)` is zero to rounding by north–south symmetry.

## Allen–Cahn equation

```julia
using Chebfun
import CairoMakie as CM

S = spinop("AC")
S.tspan = [0.0, 5.0]
u = spin(S, 128, 0.05, "plot", "off", "scheme", "etdrk4")

fig, ax, _ = CM.lines(S.init; label="t = 0", color=:gray,
                      axis=(; xlabel="x", ylabel="u(x, t)"))
CM.lines!(ax, u; label="t = 5")
CM.axislegend(ax; position=:lb)
fig
```

![Initial data and the evolved periodic Allen–Cahn profile at time five](assets/allen-cahn.png)

The Allen–Cahn gallery problem evolves under
``u_t=0.005u_{xx}+u-u^3``. By ``t=5``, much of the profile has moved
toward ``\pm1``, with narrow transitions between those regions.

## Quadrature grids

```julia
using Chebfun, LinearAlgebra
import CairoMakie as CM

x, wx = chebpts(9; nargout=2)
y, wy = legpts(9; nargout=2)
q_cc = dot(wx, exp.(x))
q_gl = dot(wy, exp.(y))

fig = CM.Figure(size=(720, 250))
ax = CM.Axis(fig[1, 1]; xlabel="Node position",
             yticks=([1, 2], ["Gauss–Legendre", "Clenshaw–Curtis"]))
CM.scatter!(ax, y, fill(1, length(y)); color=:darkorange, marker=:diamond)
CM.scatter!(ax, x, fill(2, length(x)); color=:steelblue)
CM.ylims!(ax, 0.5, 2.5)
fig
```

![Two rows of nine quadrature nodes, with endpoints included only for Clenshaw–Curtis](assets/quadrature.png)

Both rules cluster nodes near the endpoints. The Clenshaw–Curtis grid
includes the endpoints, and the Gauss–Legendre nodes lie in the interior.
