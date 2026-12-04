# Top-level wrappers from spin.m, spin2.m, spin3.m, and spinsphere.m.
# Copyright 2017 by The University of Oxford and The Chebfun Developers.

"""
    u = spin(pde, [name, value, ...])
    u = spin(S, N, dt, [pref])
    u = spin(S, N, dt, name, value, ...)
    u, t = spin(...; nargout=2)

Solve a stiff PDE in a periodic 1D domain by Fourier spectral discretization
and exponential time integration. Supply a `spinop` operator `S`, the number
of grid points `N`, and the time step `dt`. The optional preferences can
be a `spinpref` object or positional name-value pairs.

The demo names are `"AC"` (Allen–Cahn), `"Burg"` (viscous Burgers), `"BZ"`
(Belousov–Zhabotinsky), `"CH"` (Cahn–Hilliard), `"GS"` (Gray–Scott), `"KdV"`
(Korteweg–de Vries), `"KS"` (Kuramoto–Sivashinsky), `"Niko"` (Nikolaevskiy),
and `"NLS"` (nonlinear Schrödinger). See `spinop` for their operators.

The solution is a `ChebFun`, or a `ChebMatrix` for systems and multiple
output times. The rows index variables and the columns index times.
With `nargout=2`, also return the output times. Time stepping runs with
plotting off.
"""
spin(args...; nargout::Int=1) = _spin_call(spinop, spinpref, args...; nargout)

"""
    u = spin2(pde, [name, value, ...])
    u = spin2(S, N, dt, [pref])
    u = spin2(S, N, dt, name, value, ...)
    u, t = spin2(...; nargout=2)

Solve a stiff PDE in a periodic 2D domain by Fourier spectral discretization
and exponential time integration. Supply a `spinop2` operator `S`, the number
of grid points in each direction `N`, and the time step `dt`. The optional
preferences can be a `spinpref2` object or positional name-value pairs.

The demos are `"GL"` (Ginzburg–Landau), `"GS"` (Gray–Scott stripes),
`"GSspots"` (Gray–Scott spots), `"SCHNAK"` (Schnakenberg), and `"SH"`
(Swift–Hohenberg). See `spinop2` for their operators.

The solution is a `ChebFun2`, or a `ChebMatrix` for systems and multiple
output times. The rows index variables and the columns index times.
With `nargout=2`, also return the output times. Time stepping runs with
plotting off.
"""
spin2(args...; nargout::Int=1) = _spin_call(spinop2, spinpref2, args...; nargout)

"""
    u = spin3(pde, [name, value, ...])
    u = spin3(S, N, dt, [pref])
    u = spin3(S, N, dt, name, value, ...)
    u, t = spin3(...; nargout=2)

Solve a stiff PDE in a periodic 3D domain by Fourier spectral discretization
and exponential time integration. Supply a `spinop3` operator `S`, the number
of grid points in each direction `N`, and the time step `dt`. The optional
preferences can be a `spinpref3` object or positional name-value pairs.

The demos are `"GL"` (Ginzburg–Landau), `"GS"` (Gray–Scott),
`"SCHNAK"` (Schnakenberg), and `"SH"` (Swift–Hohenberg). See `spinop3`
for their operators.

The solution is a `ChebFun3`, or a `ChebMatrix` for systems and multiple
output times. The rows index variables and the columns index times.
With `nargout=2`, also return the output times. Time stepping runs with
plotting off.
"""
spin3(args...; nargout::Int=1) = _spin_call(spinop3, spinpref3, args...; nargout)

"""
    u = spinsphere(pde, [name, value, ...])
    u = spinsphere(S, N, dt, [pref])
    u = spinsphere(S, N, dt, name, value, ...)
    u, t = spinsphere(...; nargout=2)

Solve a stiff PDE on the unit sphere by the double Fourier sphere method
and IMEX time integration. Supply a `spinopsphere` operator `S`, the number
of grid points in each direction `N`, and the time step `dt`. The optional
preferences can be a `spinprefsphere` object or positional name-value pairs.

The demos are `"AC"` (Allen–Cahn), `"GL"` (Ginzburg–Landau), `"GM"`
(Gierer–Meinhardt), and `"NLS"` (nonlinear Schrödinger). See `spinopsphere`
for their operators.

The solution is a `SphereFun`, or a `ChebMatrix` for systems and multiple
output times. The rows index variables and the columns index times.
With `nargout=2`, also return the output times. Time stepping runs with
plotting off.
"""
spinsphere(args...; nargout::Int=1) =
    _spin_call(spinopsphere, spinprefsphere, args...; nargout)

function _spin_call(operator, preference, pde::Union{AbstractString,Symbol}, args...; nargout)
    S = operator(pde)
    pref = preference()
    N, dt = _spin_parseInputs!(pref, lowercase(String(pde)))
    _spinpref_setOptions!(pref, args)
    return solvepde(S, N, dt, pref; nargout)
end

function _spin_call(operator, preference, S::SpinOperator, N, dt, args...; nargout)
    isempty(args) && return solvepde(S, N, dt; nargout)
    if length(args) == 1 && args[1] isa SpinPreference
        pref = args[1]
    else
        pref = preference(args...)
    end
    return solvepde(S, N, dt, pref; nargout)
end

function _spin_parseInputs!(pref::SpinPref, pde)
    if pde == "ac"
        return 256, 1e-1
    elseif pde == "burg"
        return 512, 5e-3
    elseif pde == "bz"
        return 256, 1e-2
    elseif pde == "ch"
        return 256, 2e-2
    elseif pde == "gs"
        return 512, 2
    elseif pde == "kdv"
        return 512, 3e-6
    elseif pde == "ks"
        pref.iterplot = 100
        return 256, 1e-2
    elseif pde == "niko"
        pref.iterplot = 40
        return 256, 2.5e-2
    elseif pde == "nls"
        pref.dataplot = "real"
        pref.Ylim = [-2, 3]
        pref.iterplot = 200
        return 256, 1e-3
    end
    cheb_error("Unrecognized PDE. See the documentation for spin.")
end

function _spin_parseInputs!(pref::SpinPref2, pde)
    if pde == "gl"
        pref.Clim = [-1, 1]
        pref.iterplot = 2
        pref.Nplot = 256
        return 128, 1e-1
    elseif pde == "gs"
        pref.Clim = [.25, .8, 0, .35]
        pref.iterplot = 10
        pref.Nplot = 128
        return 64, 5
    elseif pde == "gsspots"
        pref.Clim = [.25, .85, 0, .35]
        pref.iterplot = 25
        pref.Nplot = 128
        return 64, 2
    elseif pde == "schnak"
        pref.Clim = [.7, 1.7, .65, 1.05]
        pref.iterplot = 10
        pref.Nplot = 128
        return 64, 5e-1
    elseif pde == "sh"
        pref.Clim = [-.4, .5]
        pref.iterplot = 4
        pref.Nplot = 256
        return 128, 1
    end
    cheb_error("Unrecognized PDE. See the documentation for spin2.")
end

function _spin_parseInputs!(pref::SpinPref3, pde)
    if pde == "gl"
        pref.Clim = [-1, 1]
        pref.iterplot = 2
        pref.Nplot = 64
        return 32, 1e-1
    elseif pde == "gs"
        pref.Clim = [.25, .8, 0, .35]
        pref.iterplot = 10
        pref.Nplot = 64
        return 32, 5
    elseif pde == "schnak"
        pref.Clim = [.7, 1.7, .65, 1.05]
        pref.iterplot = 10
        pref.Nplot = 64
        return 32, 5e-1
    elseif pde == "sh"
        pref.Clim = [-.4, .5]
        pref.iterplot = 4
        pref.Nplot = 64
        return 32, 1
    end
    cheb_error("Unrecognized PDE. See the documentation for spin3.")
end

function _spin_parseInputs!(pref::SpinPrefSphere, pde)
    if pde == "ac" || pde == "gl"
        pref.Clim = [-1, 1]
        pref.iterplot = 2
        pref.Nplot = 256
        return 128, 1e-1
    elseif pde == "gm"
        pref.Clim = [0, 3, 0.5, 2]
        pref.iterplot = 4
        pref.Nplot = 128
        return 64, 2e-1
    elseif pde == "nls"
        pref.colormap = "jet"
        pref.dataplot = "abs"
        pref.Clim = [0, 1]
        pref.iterplot = 1
        pref.Nplot = 256
        return 128, 1e-2
    end
    cheb_error("Unrecognized PDE. See the documentation for spinsphere.")
end

# spincomp.m
"""
    err, time = spincomp(S, N, dt, pref)

Compare the schemes in `pref.scheme` on a PDE given by `S` in one, two,
or three periodic dimensions. `N` is the fixed number of points per
dimension and `dt` is a collection of time steps. Set `pref.scheme`
to a collection of scheme names. The returned matrices have one row per
time step and one column per scheme. `err` contains relative errors
against a PECEC736 reference solution computed with half the smallest
time step. `time` contains the wall time in seconds spent time stepping.
Pass `nargout=1` for errors alone.
"""
function spincomp(S::Union{SpinOp,SpinOp2,SpinOp3}, N, dt,
                  pref::Union{SpinPref,SpinPref2,SpinPref3}; nargout::Int=2)
    schemes = pref.scheme
    if schemes isa AbstractString || schemes isa Symbol
        schemes = (schemes,)
    end
    timesteps = dt

    u0 = _spinoperator_chebmatrix(S.init)
    nVars = length(u0)
    dim = getDimension(S)
    xx = trigpts(32, u0[1].domain)
    # MATLAB's comparison uses the first interval for each grid axis.
    grid = if dim == 1
        (xx,)
    elseif dim == 2
        _sa_meshgrid(xx)
    else
        _c3meshgrid(xx)
    end

    prefu = getPreference(S)
    prefu.scheme = "pecec736"
    prefu.plot = "off"
    prefu.M = pref.M
    uexact = _spinoperator_chebmatrix(solvepde(S, N, minimum(timesteps) / 2, prefu))

    scale = 0.0
    for i in 1:nVars
        exactValues = uexact[i](grid...)
        scale = mmax(scale, mmaximum(vec(abs.(exactValues))))
    end

    err = zeros(length(timesteps), length(schemes))
    time = zeros(length(timesteps), length(schemes))
    for k in eachindex(timesteps)
        for l in eachindex(schemes)
            prefu.scheme = schemes[l]
            solution, _, time[k, l] = solvepde(S, N, timesteps[k], prefu; nargout=3)
            u = _spinoperator_chebmatrix(solution)
            if _spincomp_isNanTest(u)
                err[k, l] = NaN
            else
                for i in 1:nVars
                    temp = abs.(u[i](grid...) .- uexact[i](grid...))
                    err[k, l] = mmax(err[k, l], mmaximum(vec(temp)))
                end
            end
        end
    end

    err = err / scale
    return nargout == 1 ? err : (err, time)
end

_spincomp_isNanTest(u::ChebMatrix) = any(_spincomp_isNanTest, u.blocks)
_spincomp_isNanTest(f::ChebFun) = isnan(f)
_spincomp_isNanTest(f::ChebFun2) = isnan(f.cols) || isnan(f.rows)
_spincomp_isNanTest(f::ChebFun3) = isnan(f.cols) || isnan(f.rows) || isnan(f.tubes)
