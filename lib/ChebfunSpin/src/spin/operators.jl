# Ports of @spinop, @spinop2, @spinop3 and @spinopsphere constructors,
# transforms and grid methods. Copyright 2017 The University of Oxford
# and The Chebfun Developers.

"""
    spinop()
    spinop(pdechar)
    spinop(dom, tspan)

Construct a one-dimensional spatial operator for `u_t = L(u) + N(u)`.
Set `S.lin`, `S.nonlin` and `S.init` to the linear part, nonlinear part and
initial condition. The linear part is a constant-coefficient differential
operator. For a scalar equation, the nonlinear part can be `u -> diff(f(u), m)`
for a function `f` without derivatives. For systems, the nonlinear part
has no differentiation. Demo names are `"AC"`, `"Burg"`, `"BZ"`, `"CH"`,
`"GS"`, `"KdV"`, `"KS"`, `"Niko"` and `"NLS"`.

```julia
S = spinop([-pi, pi], [0, 1e-2])
S.lin = u -> -diff(u, 3)
S.nonlin = u -> -0.5 * diff(u.^2)
S.init = chebfun(x -> 100sin(x), S.domain, "trig")
```
"""
spinop(args...) = _spinop_construct(SpinOp, "SPINOP", args...)

"""
    spinop2()
    spinop2(pdechar)
    spinop2(dom, tspan)

Construct a two-dimensional spatial operator for `u_t = L(u) + N(u)` on a
periodic rectangle. Specify the linear part as a linear combination of
`lap`, `biharm`, `triharm`, `quadharm` and `quintharm`. The nonlinear
part is a constant-coefficient function of the solution with no
derivatives. Set `S.lin`, `S.nonlin` and `S.init` after construction.
Demo names are `"GL"`, `"GS"`, `"GSspots"`, `"SCHNAK"` and `"SH"`.
"""
spinop2(args...) = _spinop_construct(SpinOp2, "SPINOP2", args...)

"""
    spinop3()
    spinop3(pdechar)
    spinop3(dom, tspan)

Construct a three-dimensional spatial operator for `u_t = L(u) + N(u)` on a
periodic box. The linear part is a linear combination of Laplacian powers
as in `spinop2`. The nonlinear part is a constant-coefficient function of
the solution with no derivatives. Set `S.lin`, `S.nonlin` and `S.init`
after construction. Demo names are `"GL"`, `"GS"`, `"SCHNAK"` and `"SH"`.
"""
spinop3(args...) = _spinop_construct(SpinOp3, "SPINOP3", args...)

"""
    spinopsphere()
    spinopsphere(pdechar)
    spinopsphere(tspan)

Construct a spatial operator for `u_t = L(u) + N(u)` on the unit sphere.
The linear part has the form `u -> A * lap(u)`. The nonlinear part is a
constant-coefficient function of the solution with no derivatives.
Set `S.lin`, `S.nonlin` and `S.init` after construction. Demo names are
`"AC"`, `"GL"`, `"GM"` and `"NLS"`.
"""
function spinopsphere(args...)
    T = SpinOpSphere
    isempty(args) && return T(Float64[], nothing, nothing, nothing, Float64[])
    length(args) == 1 || cheb_error("SPINOPSPHERE:constructor", "Too many input arguments.")
    arg = only(args)
    dom = [-pi, pi, 0.0, pi]
    if arg isa Union{AbstractString,Symbol}
        L, N, tspan, u0 = _spinop_parseInputs(T, Val(Symbol(lowercase(String(arg)))))
        return T(dom, u0, L, N, tspan)
    elseif _spinop_isnumeric(arg)
        return T(dom, nothing, nothing, nothing, _spinop_domainvec(arg))
    end
    cheb_error("SPINOPSPHERE:constructor",
               "The single argument to SPINOPSPHERE should be a string or a numeric vector.")
end

_spinop_isnumeric(x) = x isa Union{Real,AbstractArray{<:Real},Tuple{Vararg{Real}}}
_spinop_domainvec(x::Real) = [Float64(x)]
_spinop_domainvec(x) = vec(Float64.(collect(x)))

function _spinop_construct(::Type{T}, name, args...) where {T<:Union{SpinOp,SpinOp2,SpinOp3}}
    if isempty(args)
        return T(Float64[], nothing, nothing, nothing, Float64[])
    elseif length(args) == 1
        arg = only(args)
        arg isa Union{AbstractString,Symbol} ||
            cheb_error(name * ":constructor", "The single argument to $name should be a string.")
        L, N, dom, tspan, u0 = _spinop_parseInputs(T, Val(Symbol(lowercase(String(arg)))))
        return T(dom, u0, L, N, tspan)
    elseif length(args) == 2
        all(_spinop_isnumeric, args) ||
            cheb_error(name * ":constructor", "The two arguments to $name should be numeric.")
        dom, tspan = _spinop_domainvec.(args)
        return T(dom, nothing, nothing, nothing, tspan)
    end
    cheb_error(name * ":constructor", "Too many input arguments.")
end

# Specialize on the demo name so only the selected initial condition is compiled.
function _spinop_parseInputs(::Type{SpinOp}, ::Val{pde}) where {pde}
    if pde === :ac
        L = u -> 5e-3 * diff(u, 2)
        N = u -> u .- u.^3
        dom = [0.0, 2pi]
        tspan = [0.0, 500.0]
        u0 = chebfun(x -> 1/3 * mtanh(2sin(x)) - mexp(-23.5*(x-pi/2)^2) +
                         mexp(-27*(x-4.2)^2) + mexp(-38*(x-5.4)^2), dom, "trig")
    elseif pde === :burg
        L = u -> 1e-3 * diff(u, 2)
        N = u -> -0.5 * diff(u.^2)
        dom = [-1.0, 1.0]
        tspan = [0.0, 20.0]
        u0 = chebfun(x -> (1-x^2)*mexp(-30*(x+1/2)^2), dom, "trig")
    elseif pde === :bz
        L = (u, v, w) -> [1e-5*diff(u, 2); 2e-5*diff(v, 2); 1e-5*diff(w, 2)]
        N = (u, v, w) -> [u + v - u.*v - u.^2; w - v - u.*v; u - w]
        dom = [-1.0, 1.0]
        tspan = [0.0, 30.0]
        u01 = chebfun(x -> mexp(-100*(x+0.5)^2), dom, "trig")
        u02 = chebfun(x -> mexp(-100*x^2), dom, "trig")
        u03 = chebfun(x -> mexp(-100*(x-0.5)^2), dom, "trig")
        u0 = [u01; u02; u03]
    elseif pde === :ch
        L = u -> -1e-2 * (diff(u, 2) + 1e-3*diff(u, 4))
        N = u -> 1e-2 * diff(u.^3, 2)
        dom = [-1.0, 1.0]
        tspan = [0.0, 100.0]
        u0 = chebfun(x -> 1/5*mpower(sin(4pi*x), 5) - 4/5*sin(pi*x), dom, "trig")
    elseif pde === :gs
        L = (u, v) -> [diff(u, 2); 1e-2*diff(v, 2)]
        N = (u, v) -> [2e-2*(1 .- u) - u.*v.^2; -8.62e-2*v + u.*v.^2]
        G = 50.0
        dom = G * [-1, 1]
        tspan = [0.0, 8000.0]
        u01 = chebfun(x -> 1 - 1/2*mpower(sin(pi*(x-G)/(2G)), 100), dom, "trig")
        u02 = chebfun(x -> 1/4*mpower(sin(pi*(x-G)/(2G)), 100), dom, "trig")
        u0 = [u01; u02]
    elseif pde === :kdv
        L = u -> -diff(u, 3)
        N = u -> -0.5 * diff(u.^2)
        dom = [-pi, Float64(pi)]
        A, B = 25.0, 16.0
        tspan = [0.0, 0.03015]
        u0 = chebfun(x -> 3A^2 * inv(mcosh(0.5A*(x+2)))^2 +
                         3B^2 * inv(mcosh(0.5B*(x+1)))^2, dom, "trig")
    elseif pde === :ks
        L = u -> -diff(u, 2) - diff(u, 4)
        N = u -> -0.5 * diff(u.^2)
        dom = [0.0, 32pi]
        tspan = [0.0, 200.0]
        u0 = chebfun(x -> cos(x/16)*(1 + sin((x-1)/16)), dom, "trig")
    elseif pde === :niko
        L = u -> 0.1*diff(u, 2) + diff(u, 4) + diff(u, 6)
        N = u -> -0.5 * diff(u.^2)
        dom = [0.0, 32pi]
        tspan = [0.0, 300.0]
        u0 = chebfun(x -> cos(x/16)*(1 + sin((x-1)/16)), dom, "trig")
    elseif pde === :nls
        L = u -> im * diff(u, 2)
        N = u -> im * abs.(u).^2 .* u
        dom = [-pi, Float64(pi)]
        tspan = [0.0, 20.0]
        A, B = 1.0, 1.0
        u0 = chebfun(x -> (2B^2/(2 - msqrt(2)*msqrt(2-B^2)*cos(A*B*x)) - 1)*A, dom, "trig")
    else
        cheb_error("SPINOP:parseInputs", "Unrecognized PDE.")
    end
    return L, N, dom, tspan, u0
end

function _spinop_parseInputs(::Type{SpinOp2}, ::Val{pde}) where {pde}
    if pde === :gl
        L = u -> lap(u)
        N = u -> u - (1 + 1.5im)*u.*abs.(u).^2
        dom = [0.0, 100.0, 0.0, 100.0]
        tspan = [0.0, 100.0]
        u0 = randnfun2(4, dom, "trig")
        u0 = u0/norm(u0, Inf)
    elseif pde === :gs || pde === :gsspots
        L = (u, v) -> [2e-5*lap(u); 1e-5*lap(v)]
        F, K = pde === :gs ? (0.030, 0.057) : (0.026, 0.059)
        N = (u, v) -> [F*(1 .- u) - u.*v.^2; -(F+K)*v + u.*v.^2]
        G = 1.0
        dom = G * [0, 1, 0, 1]
        tspan = [0.0, 5000.0]
        u01 = chebfun2((x, y) -> 1 - mexp(-100*((x-G/2.05)^2 + (y-G/2.05)^2)), dom, "trig")
        u02 = chebfun2((x, y) -> mexp(-100*((x-G/2)^2 + 2*(y-G/2)^2)), dom, "trig")
        u0 = [u01; u02]
    elseif pde === :schnak
        L = (u, v) -> [lap(u); 10*lap(v)]
        N = (u, v) -> [3*(0.1 .- u + u.^2 .* v); 3*(0.9 .- u.^2 .* v)]
        G = 50.0
        dom = G * [0, 1, 0, 1]
        tspan = [0.0, 500.0]
        u01 = chebfun2((x, y) -> 1 - mexp(-2*((x-G/2.15)^2 + (y-G/2.15)^2)), dom, "trig")
        u02 = chebfun2((x, y) -> 0.9/(0.1+0.9)^2 + mexp(-2*((x-G/2)^2 + 2*(y-G/2)^2)), dom, "trig")
        u0 = [u01; u02]
    elseif pde === :sh
        L = u -> -2*lap(u) - biharm(u)
        N = u -> -0.9*u - u.^3
        G = 50.0
        dom = G * [0, 1, 0, 1]
        tspan = [0.0, 800.0]
        u0 = randnfun2(4, dom, "trig")
        u0 = u0/norm(u0, Inf)
    else
        cheb_error("SPINOP2:parseInputs", "Unrecognized PDE.")
    end
    return L, N, dom, tspan, u0
end

function _spinop_parseInputs(::Type{SpinOp3}, ::Val{pde}) where {pde}
    if pde === :gl
        L = u -> lap(u)
        N = u -> u - (1 + 1.5im)*u.*abs.(u).^2
        dom = [0.0, 50.0, 0.0, 50.0, 0.0, 50.0]
        tspan = [0.0, 100.0]
        vals = 0.1*randn(32, 32, 32)
        u0 = chebfun3(vals, dom, "trig")
    elseif pde === :gs
        L = (u, v) -> [2e-5*lap(u); 1e-5*lap(v)]
        F, K = 0.030, 0.057
        N = (u, v) -> [F*(1 .- u) - u.*v.^2; -(F+K)*v + u.*v.^2]
        G = 0.5
        dom = G * [0, 1, 0, 1, 0, 1]
        tspan = [0.0, 5000.0]
        u01 = chebfun3((x, y, z) ->
            1 - mexp(-500*((x-G/2.05)^2 + (y-G/2.05)^2 + (z-G/2.15)^2)), dom, "trig")
        u02 = chebfun3((x, y, z) ->
            mexp(-500*((x-G/2)^2 + 2*(y-G/2)^2 + 2*(z-G/2)^2)), dom, "trig")
        u0 = [u01; u02]
    elseif pde === :schnak
        L = (u, v) -> [lap(u); 10*lap(v)]
        N = (u, v) -> [3*(0.1 .- u + u.^2 .* v); 3*(0.9 .- u.^2 .* v)]
        G = 25.0
        dom = G * [0, 1, 0, 1, 0, 1]
        tspan = [0.0, 500.0]
        u01 = chebfun3((x, y, z) ->
            1 - mexp(-2*((x-G/2.15)^2 + (y-G/2.15)^2 + (z-G/2.15)^2)), dom, "trig")
        u02 = chebfun3((x, y, z) ->
            0.9/(0.1+0.9)^2 + mexp(-2*((x-G/2)^2 + 2*(y-G/2)^2 + 2*(z-G/2)^2)),
            dom, "trig")
        u0 = [u01; u02]
    elseif pde === :sh
        L = u -> -2*lap(u) - biharm(u)
        N = u -> -0.9*u - u.^3
        G = 25.0
        dom = G * [0, 1, 0, 1, 0, 1]
        tspan = [0.0, 800.0]
        vals = 0.1*randn(32, 32, 32)
        u0 = chebfun3(vals, dom, "trig")
    else
        cheb_error("SPINOP3:parseInputs", "Unrecognized PDE.")
    end
    return L, N, dom, tspan, u0
end

function _spinop_parseInputs(::Type{SpinOpSphere}, ::Val{pde}) where {pde}
    if pde === :ac
        L = u -> 1e-2*lap(u)
        N = u -> u .- u.^3
        tspan = [0.0, 60.0]
        u0 = spherefun((x, y, z) -> cos(mcosh(5*x*z) - 10*y))
    elseif pde === :gl
        L = u -> 1e-3*lap(u)
        N = u -> u - (1 + 1.5im)*u.*abs.(u).^2
        u0 = randnfunsphere(0.1)
        u0 = u0/norm(u0, Inf)
        tspan = [0.0, 100.0]
    elseif pde === :gm
        L = (u, v) -> [4e-3*lap(u); 4e-2*lap(v)]
        N = (u, v) -> [u.^2 ./ v - u; u.^2 - v]
        tspan = [0.0, 80.0]
        u01 = spherefun((x, y, z) -> 1 + 0.1*(cos(20x) + cos(20z) + cos(20y)))
        u02 = spherefun((x, y, z) -> 1 - 0.1*(cos(20x) + cos(20z) + cos(20y)))
        u0 = chebmatrix(Any[u01, u02])
    elseif pde === :nls
        L = u -> im*lap(u)
        N = u -> im*u.*abs.(u).^2
        tspan = [0.0, 3.0]
        A, B = 1.0, 1.0
        u0 = spherefun((lam, th) -> (2B^2/(2 - msqrt(2)*msqrt(2-B^2)*cos(A*B*th)) - 1)*A)
        u0 = 0.1*u0 + spherefun_sphharm(8, 6)
        u0 = rotate(u0/norm(u0, Inf), 0, -pi/4, 0)
    else
        cheb_error("SPINOPSPHERE:parseInputs", "Unrecognized PDE.")
    end
    return L, N, tspan, u0
end

"""Return the Chebfun constructor for the operator's spatial domain."""
getChebfunType(::SpinOp) = chebfun
getChebfunType(::SpinOp2) = chebfun2
getChebfunType(::SpinOp3) = chebfun3
getChebfunType(::SpinOpSphere) = spherefun

"""Construct the corresponding default time-stepping preferences."""
getPreference(::SpinOp) = spinpref()
getPreference(::SpinOp2) = spinpref2()
getPreference(::SpinOp3) = spinpref3()
getPreference(::SpinOpSphere) = spinprefsphere()

"""Return the spatial dimension, or `"unit sphere"` for `SpinOpSphere`."""
getDimension(::SpinOp) = 1
getDimension(::SpinOp2) = 2
getDimension(::SpinOp3) = 3
getDimension(::SpinOpSphere) = "unit sphere"

"""Does the Fourier discretization store its linear part as a diagonal?"""
isDiag(::Union{SpinOp,SpinOp2,SpinOp3}) = true
isDiag(::SpinOpSphere) = false

"""Return the computational mesh with `N` equally spaced nodes per direction."""
getGrid(::SpinOp, N, dom) = (trigpts(N, dom[1:2]),)
getGrid(::SpinOp2, N, dom) = _sa_meshgrid(trigpts(N, dom[1:2]), trigpts(N, dom[3:4]))
getGrid(::SpinOp3, N, dom) = _c3meshgrid(
    trigpts(N, dom[1:2]), trigpts(N, dom[3:4]), trigpts(N, dom[5:6]))
getGrid(::SpinOpSphere, N, dom) = _sa_meshgrid(trigpts(N, dom[1:2]), trigpts(N, [-pi, pi]))

"""Return the forward Fourier transform used by `S`."""
getVals2CoeffsTransform(::SpinOp) = mfft
getVals2CoeffsTransform(::SpinOp2) = u -> mfft(mfft(u, nothing, 1), nothing, 2)
getVals2CoeffsTransform(::SpinOp3) = u -> _spinop_transform3(mfft, u)
getVals2CoeffsTransform(::SpinOpSphere) = u ->
    vec(permutedims(vals2coeffs(TrigTech, permutedims(vals2coeffs(TrigTech, u)))))

"""Return the inverse Fourier transform used by `S`."""
getCoeffs2ValsTransform(::SpinOp) = mifft
getCoeffs2ValsTransform(::SpinOp2) = u -> mifft(mifft(u, nothing, 1), nothing, 2)
getCoeffs2ValsTransform(::SpinOp3) = u -> _spinop_transform3(mifft, u)

function getCoeffs2ValsTransform(::SpinOpSphere)
    return u -> begin
        n = isqrt(length(u))
        c = reshape(u, n, n)
        permutedims(coeffs2vals(TrigTech, permutedims(coeffs2vals(TrigTech, c))))
    end
end

# MATLAB fftn/ifftn operate along each axis in succession. Flatten the
# remaining dimensions into columns to use the batched MATLAB-compatible
# transforms.
function _spinop_transform3(transform, u)
    m, n, p = size(u)
    first = reshape(transform(reshape(u, m, n*p), nothing, 1), m, n, p)
    second = permutedims(first, (2, 1, 3))
    second = reshape(transform(reshape(second, n, m*p), nothing, 1), n, m, p)
    third = permutedims(second, (3, 2, 1))
    third = reshape(transform(reshape(third, p, m*n), nothing, 1), p, m, n)
    return permutedims(third, (2, 3, 1))
end

"""Mask of Fourier coefficients excluded by the two-thirds dealiasing rule."""
function getDealiasingIndexes(S::SpinOperator, N, nVars)
    N, nVars = Int(N), Int(nVars)
    dim = S isa SpinOpSphere ? 2 : getDimension(S)
    toOne = N÷2 + 1 - cld(N, 6):N÷2 + cld(N, 6)
    idx = falses(ntuple(_ -> N, dim))
    idx[ntuple(_ -> toOne, dim)...] .= true
    return repeat(idx; outer = (nVars, ntuple(_ -> 1, dim-1)...))
end

"""Reshape the discrete values before constructing the solution objects."""
reshapeData(::SpinOperator, data, nVars) = data

function reshapeData(::SpinOpSphere, data, nVars)
    # Extract theta in [0, pi] from the doubled-up DFS grid and append
    # the theta = pi row, which is the periodic copy of theta = -pi.
    nVars = Int(nVars)
    N = size(last(data), 1) ÷ nVars
    theta = [N÷2+1:N; 1]
    return [vcat((real.(v[(k-1)*N .+ theta, :]) for k in 1:nVars)...) for v in data]
end

"""Add repeated endpoints to the periodic grid, restricting theta to `[0, pi]` on the sphere."""
function reshapeGrid(::SpinOp, grid)
    x = grid[1]
    return ([x; 2*x[end] - x[end-1]],)
end

function reshapeGrid(::SpinOp2, grid)
    x, y = grid
    x = [x 2*x[:, end] - x[:, end-1]]
    x = [x; x[1:1, :]]
    y = [y; 2*y[end:end, :] - y[end-1:end-1, :]]
    y = [y y[:, 1]]
    return x, y
end

function reshapeGrid(::SpinOp3, grid)
    x, y, z = grid
    x = cat(x, 2*x[:, end:end, :] - x[:, end-1:end-1, :]; dims = 2)
    x = cat(x, x[1:1, :, :]; dims = 1)
    x = cat(x, x[:, :, 1:1]; dims = 3)
    y = cat(y, 2*y[end:end, :, :] - y[end-1:end-1, :, :]; dims = 1)
    y = cat(y, y[:, 1:1, :]; dims = 2)
    y = cat(y, y[:, :, 1:1]; dims = 3)
    z = cat(z, 2*z[:, :, end:end] - z[:, :, end-1:end-1]; dims = 3)
    z = cat(z, z[1:1, :, :]; dims = 1)
    z = cat(z, z[:, 1:1, :]; dims = 2)
    return x, y, z
end

function reshapeGrid(::SpinOpSphere, grid)
    lon, theta = reshapeGrid(spinop2(), grid)
    N = size(grid[1], 1)
    return lon[N÷2+1:end, :], theta[N÷2+1:end, :]
end
