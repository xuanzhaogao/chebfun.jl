# Common infrastructure of the ODE solvers: argument processing, mass
# matrices, event location, output handling and solution structures.
#
# Conventions (MATLAB-compatible):
#   odefun(t, y, extra...)  -> dy/dt (vector; a scalar is accepted for neq=1)
#   events(t, y, extra...)  -> (value, isterminal, direction)
#   outputfcn(t, y, flag)   -> status (true stops the integration); called
#                              with (tspan, y0, "init"), (tnew, ynew, "") and
#                              ([], [], "done").  `t` is a Vector, `y` a
#                              neq x k Matrix.
#
# Solution structure (nargout = 1): MStruct with fields
#   solver  :: String             ("ode45", ...)
#   extdata :: MStruct(odefun, options, varargin)
#   x       :: 1 x N Matrix{Float64}   (MATLAB row vector)
#   y       :: neq x N Matrix
#   xe, ye, ie (only if Events are used): 1 x ne, neq x ne, 1 x ne Matrices
#   stats   :: MStruct(nsteps, nfailed, nfevals, ...)
#   idata   :: solver specific interpolation data (used by `deval`)

# ------------------------------------------------------------------ helpers --

_ode_vec(T, v::Number) = T[v]
_ode_vec(T, v::AbstractArray) = Vector{T}(vec(v))
_ode_vec(T, v::Tuple) = T[x for x in v]

# Element type of the solution: Float64 or ComplexF64.
function _ode_iscomplex(v)
    T = eltype(v)
    return T <: Complex || (!(T <: Real) && any(x -> x isa Complex, v))
end

_ode_eltype(y, f) = (_ode_iscomplex(y) || _ode_iscomplex(f)) ? ComplexF64 : Float64

_ode_numvec(x::Number) = [Float64(x)]
_ode_numvec(x::AbstractArray) = Vector{Float64}(vec(x))

# Inf-norm of x ./ w (no allocation)
function _ode_infnormw(x::AbstractVector, w::AbstractVector)
    m = 0.0
    @inbounds for i in eachindex(x)
        v = abs(x[i]) / w[i]
        m = (v > m || isnan(v)) ? v : m
    end
    return m
end

# max(max(abs(y), abs(ynew)), threshold)
function _ode_errwt(y::AbstractVector, ynew::AbstractVector, threshold::AbstractVector)
    w = similar(threshold, length(y))
    nt = length(threshold)
    @inbounds for i in eachindex(y)
        w[i] = max(max(abs(y[i]), abs(ynew[i])), threshold[nt == 1 ? 1 : i])
    end
    return w
end

function _ode_maxabsthr(y::AbstractVector, threshold::AbstractVector)
    nt = length(threshold)
    return [max(abs(y[i]), threshold[nt == 1 ? 1 : i]) for i in eachindex(y)]
end

# -------------------------------------------------------- argument handling --

# Keep the user callback out of the integration loop's specialization key.
struct _ODERawRHS{E<:Tuple}
    callback::Any
    extras::E
end

(rhs::_ODERawRHS)(t, y) = rhs.callback(t, y, rhs.extras...)

mutable struct _ODECountedRHS{T,Promote,E<:Tuple}
    raw::_ODERawRHS{E}
    nfe::Base.RefValue{Int}
    t::Float64
end

function (rhs::_ODECountedRHS{T,Promote})(t::Float64, y) where {T,Promote}
    rhs.nfe[] += 1
    # The wrapper is local to the solve. Pass time through its unboxed field
    # so dynamic dispatch on the callback needs no boxed time per stage.
    rhs.t = t
    result = _ode_evalRHS(rhs.raw.callback, rhs, y)
    return result::(Promote ? Union{Vector{Float64},Vector{ComplexF64}} : Vector{T})
end

function (rhs::_ODECountedRHS)(t::Real, y)
    rhs.nfe[] += 1
    return _ode_evalRHS(rhs.raw.callback, rhs, y, t)
end

# The callback and conversion specialize together, independently of the solver.
@noinline function _ode_evalRHS(callback, rhs::_ODECountedRHS{T,Promote}, y, t = rhs.t) where {T,Promote}
    fy = callback(t, y, rhs.raw.extras...)
    return _ode_vec(Promote ? _ode_eltype(y, fy) : T, fy)
end

"""
Process the arguments common to all ODE solvers (MATLAB `odearguments`).
Returns a NamedTuple. The counted right-hand side `fcn(t, y)` normally
returns `Vector{T}`. With `promote_rhs`, real inputs can also yield a complex
derivative. `nfe` is a `Ref{Int}` counting the evaluations.
"""
Base.@nospecializeinfer function _ode_arguments(
    solver::String, @nospecialize(odefun), tspan, y0, options, extras;
    explicit_mass::Bool = true, promote_rhs::Bool = false)
    if options === nothing || (options isa AbstractArray && isempty(options))
        options = odeset()
    end
    options isa MStruct || cheb_error("MATLAB:odearguments:OptsNotStruct",
        "Options must be a structure created with ODESET.")
    tspan = _ode_numvec(tspan)
    ntspan = length(tspan)
    ntspan == 1 && cheb_error("MATLAB:odearguments:SizeTspan",
        "The vector TSPAN must have at least two elements.")
    t0 = tspan[1]
    tfinal = tspan[end]
    t0 == tfinal && cheb_error("MATLAB:odearguments:TspanEndpointsNotDistinct",
        "The last entry in tspan must be different from the first entry.")
    tdir = sign(tfinal - t0)
    any(tdir .* diff(tspan) .<= 0) && cheb_error("MATLAB:odearguments:TspanNotMonotonic",
        "The entries in tspan must strictly increase or decrease.")

    y0v = y0 isa Number ? [y0] : vec(collect(y0))
    neq = length(y0v)
    nfe = Ref(0)
    raw = _ODERawRHS(odefun, extras)
    f0raw = raw(t0, y0v isa Vector{<:Union{Float64,ComplexF64}} ? copy(y0v) : float.(y0v))
    nfe[] += 1
    T = _ode_eltype(y0v, f0raw)
    y0T = Vector{T}(y0v)
    f0 = _ode_vec(T, f0raw)
    length(f0) == neq || cheb_error("MATLAB:odearguments:SizeIC",
        "$solver: the number of elements of odefun(t0, y0) ($(length(f0))) must " *
        "equal the length of the initial conditions vector ($neq).")
    fcn = _ODECountedRHS{T,promote_rhs,typeof(extras)}(raw, nfe, t0)

    rtol = odeget(options, "RelTol", 1e-3)
    (rtol isa Number && rtol > 0) || cheb_error("MATLAB:odearguments:RelTolNotPosScalar",
        "RelTol must be a positive scalar.")
    rtol = Float64(rtol)
    if rtol < 100 * eps()
        cheb_warn("MATLAB:odearguments:RelTolIncrease",
                  "RelTol has been increased to $(100*eps()).")
        rtol = 100 * eps()
    end
    atol = _ode_numvec(odeget(options, "AbsTol", 1e-6))
    any(atol .<= 0) && cheb_error("MATLAB:odearguments:AbsTolNotPos",
        "AbsTol must be positive.")
    normcontrol = _ode_onoff(odeget(options, "NormControl", "off"))
    if normcontrol
        length(atol) == 1 || cheb_error("MATLAB:odearguments:NonScalarAbsTol",
            "Solving with NormControl ON requires a scalar AbsTol.")
        normy = norm(y0T)
    else
        (length(atol) == 1 || length(atol) == neq) || cheb_error(
            "MATLAB:odearguments:SizeAbsTol",
            "Solving $solver requires a scalar AbsTol, or a vector AbsTol of length $neq.")
        normy = 0.0
    end
    threshold = atol ./ rtol
    hmax = min(abs(tfinal - t0), abs(Float64(odeget(options, "MaxStep", 0.1 * abs(tfinal - t0)))))
    hmax > 0 || cheb_error("MATLAB:odearguments:MaxStepLEzero",
        "MaxStep must be greater than zero.")
    htry = odeget(options, "InitialStep", nothing)
    if htry !== nothing
        htry = abs(Float64(htry))
        htry > 0 || cheb_error("MATLAB:odearguments:InitialStepLEzero",
            "InitialStep must be greater than zero.")
    end

    # Mass matrix (explicit solvers solve M y' = f as y' = M \ f).
    Mfun = odeget(options, "Mass", nothing)
    mstate = lowercase(String(odeget(options, "MStateDependence", "weak")))
    Mtype = 0       # 0: none, 1: constant, 2: M(t), 3: M(t,y)
    if Mfun isa Function
        Mtype = mstate == "none" ? 2 : 3
    elseif Mfun !== nothing
        Mtype = 1
    end
    if explicit_mass && Mtype > 0
        if Mtype == 1
            Mlu = lu(Matrix(_ode_fullmat(Mfun)))
            f0 = Mlu \ f0
            fcn0 = fcn
            fcn = (t, y) -> Mlu \ fcn0(t, y)
        elseif Mtype == 2
            f0 = Matrix(_ode_fullmat(Mfun(t0))) \ f0
            fcn0 = fcn
            fcn = (t, y) -> Matrix(_ode_fullmat(Mfun(t))) \ fcn0(t, y)
        else
            f0 = Matrix(_ode_fullmat(Mfun(t0, y0T))) \ f0
            fcn0 = fcn
            fcn = (t, y) -> Matrix(_ode_fullmat(Mfun(t, y))) \ fcn0(t, y)
        end
    end

    return (solver = solver, fcn = fcn, nfe = nfe, raw = raw, T = T,
            tspan = tspan, ntspan = ntspan, t0 = t0, tfinal = tfinal, tdir = tdir,
            y0 = y0T, neq = neq, f0 = f0, options = options,
            rtol = rtol, atol = atol, normcontrol = normcontrol, normy = normy,
            threshold = threshold, hmax = hmax, htry = htry,
            Mtype = Mtype, Mfun = Mfun, extras = extras)
end

# Non-negativity constraints (Shampine, Thompson, Kierzenka & Byrne 2005).
function _ode_nonnegative(a, options; allow_normcontrol::Bool = false)
    nn = odeget(options, "NonNegative", nothing)
    nn === nothing && return Int[]
    idx = Int.(vec(collect(nn)))
    isempty(idx) && return Int[]
    a.normcontrol && !allow_normcontrol && cheb_error("MATLAB:odenonnegative:NonNegativeWithNormControl",
        "NonNegative option cannot be used with NormControl on.")
    return idx
end

# ------------------------------------------------------------------- events --

function _ode_evcall(evfun, t, y, extras)
    r = evfun(t, y, extras...)
    if r isa Tuple
        v = _ode_numvec(r[1])
        term = length(r) >= 2 ? _ode_numvec(r[2]) : zeros(length(v))
        dir = length(r) >= 3 ? _ode_numvec(r[3]) : zeros(length(v))
    else
        v = _ode_numvec(r)
        term = zeros(length(v))
        dir = zeros(length(v))
    end
    isempty(dir) && (dir = zeros(length(v)))
    length(term) == 1 && length(v) > 1 && (term = fill(term[1], length(v)))
    length(dir) == 1 && length(v) > 1 && (dir = fill(dir[1], length(v)))
    return v, term .!= 0, dir
end

mutable struct _ODEEvents{V}
    fun::Any
    extras::Tuple
    v::Vector{Float64}         # event values at the current point
    te::Vector{Float64}
    ye::Vector{V}
    ie::Vector{Int}
end

function _ode_events_init(a, T; V = Vector{T})
    evfun = odeget(a.options, "Events", nothing)
    evfun === nothing && return nothing
    v, _, _ = _ode_evcall(evfun, a.t0, a.y0, a.extras)
    return _ODEEvents{V}(evfun, Tuple(a.extras), v, Float64[], V[], Int[])
end

"""
Locate zero crossings of the event functions in the step [t, tnew]
using the interpolant `ntrp(tt)` (Illinois-modified regula falsi, cf.
Shampine & Reichelt 1997, Sec. 5).  Returns `(te, ye, ie, vnew, stop)`.
"""
function _ode_zero(ntrp, ev::_ODEEvents{V}, t, y, tnew, ynew, t0) where {V}
    tol = 128 * max(eps(t), eps(tnew))
    tol = min(tol, abs(tnew - t))
    tdir = sign(tnew - t)
    te = Float64[]; ye = V[]; ie = Int[]
    stop = false
    vnew, isterm, direction = _ode_evcall(ev.fun, tnew, ynew, ev.extras)
    crossing(vl, vr) = [i for i in eachindex(vl)
                        if sign(vl[i]) != sign(vr[i]) && direction[i] * (vr[i] - vl[i]) >= 0]
    tL, yL, vL = t, y, copy(ev.v)
    tR, yR, vR = tnew, ynew, copy(vnew)
    ttry, ytry, vtry = tR, yR, vR
    while true
        lastmoved = 0
        indzc = Int[]
        while true
            indzc = crossing(vL, vR)
            if isempty(indzc)
                lastmoved != 0 && cheb_error("MATLAB:odezero:LostEvent",
                    "Lost an event in the course of locating it.")
                return te, ye, ie, vnew, stop
            end
            delta = tR - tL
            abs(delta) <= tol && break
            if tL == t && any(i -> vL[i] == 0 && vR[i] != 0, indzc)
                ttry = tL + tdir * 0.5 * tol
            else
                # regula falsi step, taking the leftmost candidate
                change = 1.0
                for j in indzc
                    if vL[j] == 0
                        if tdir * ttry > tdir * tR && vtry[j] != vR[j]
                            maybe = 1.0 - vR[j] * (ttry - tR) / ((vtry[j] - vR[j]) * delta)
                            (maybe < 0 || maybe > 1) && (maybe = 0.5)
                        else
                            maybe = 0.5
                        end
                    elseif vR[j] == 0
                        if tdir * ttry < tdir * tL && vtry[j] != vL[j]
                            maybe = vL[j] * (tL - ttry) / ((vtry[j] - vL[j]) * delta)
                            (maybe < 0 || maybe > 1) && (maybe = 0.5)
                        else
                            maybe = 0.5
                        end
                    else
                        maybe = -vL[j] / (vR[j] - vL[j])
                    end
                    change = min(change, maybe)
                end
                change *= abs(delta)
                change = max(0.5 * tol, min(change, abs(delta) - 0.5 * tol))
                ttry = tL + tdir * change
            end
            ytry = ntrp(ttry)
            vtry, _, _ = _ode_evcall(ev.fun, ttry, ytry, ev.extras)
            if !isempty(crossing(vL, vtry))
                # move the right end leftwards
                tR, ttry = ttry, tR
                yR, ytry = ytry, yR
                vR, vtry = vtry, vR
                if lastmoved == 2
                    for i in eachindex(vL)
                        m = 0.5 * vL[i]
                        abs(m) >= floatmin(Float64) && (vL[i] = m)
                    end
                end
                lastmoved = 2
            else
                tL, ttry = ttry, tL
                yL, ytry = ytry, yL
                vL, vtry = vtry, vL
                if lastmoved == 1
                    for i in eachindex(vR)
                        m = 0.5 * vR[i]
                        abs(m) >= floatmin(Float64) && (vR[i] = m)
                    end
                end
                lastmoved = 1
            end
        end
        for i in indzc
            push!(te, tR); push!(ye, copy(yR)); push!(ie, i)
        end
        if any(i -> isterm[i], indzc)
            tL != t0 && (stop = true)
            break
        elseif abs(tnew - tR) <= tol
            break
        else
            ttry, ytry, vtry = tR, yR, vR
            tL = tR + tdir * 0.5 * tol
            yL = ntrp(tL)
            vL, _, _ = _ode_evcall(ev.fun, tL, yL, ev.extras)
            tR, yR, vR = tnew, ynew, copy(vnew)
        end
    end
    return te, ye, ie, vnew, stop
end

# ------------------------------------------------------------------- output --

mutable struct _ODEOutput{V}
    mode::Symbol              # :sol, :steps, :tspan
    refine::Int
    tspan::Vector{Float64}
    next::Int
    tdir::Float64
    tout::Vector{Float64}
    yout::Vector{V}
    outfcn::Any
    outsel::Vector{Int}
end

function _ode_output_init(a, nargout::Int, default_refine::Int,
                          ::Type{V} = Vector{a.T}) where {V}
    refine = Int(odeget(a.options, "Refine", default_refine))
    if nargout == 1
        mode = :sol
    elseif a.ntspan > 2
        mode = :tspan
    else
        mode = :steps
    end
    outfcn = odeget(a.options, "OutputFcn", nothing)
    outsel = odeget(a.options, "OutputSel", nothing)
    outsel = outsel === nothing ? collect(1:a.neq) : Int.(vec(collect(outsel)))
    o = _ODEOutput{V}(mode, max(refine, 1), a.tspan, 2, a.tdir, [a.t0], V[copy(a.y0)],
                      outfcn, outsel)
    if outfcn !== nothing
        outfcn(copy(a.tspan), a.y0[outsel], "init")
    end
    return o
end

"""
Record the output of a successful step [t, tnew].  `ntrp(tt)` evaluates the
continuous extension.  `stop` indicates termination by an event.
Returns `true` if an OutputFcn requested a stop.
"""
function _ode_output_step!(o::_ODEOutput{V}, ntrp, t, tnew, ynew, stop::Bool) where {V}
    tnewout = Float64[]
    ynewout = V[]
    if o.mode == :sol
        push!(tnewout, tnew); push!(ynewout, copy(ynew))
    elseif o.mode == :steps
        if o.refine > 1
            h = tnew - t
            for k in 1:o.refine-1
                tt = t + h * (k / o.refine)
                push!(tnewout, tt); push!(ynewout, ntrp(tt))
            end
        end
        push!(tnewout, tnew); push!(ynewout, copy(ynew))
    else
        tspan = o.tspan
        while o.next <= length(tspan)
            if o.tdir * (tnew - tspan[o.next]) < 0
                if stop
                    push!(tnewout, tnew); push!(ynewout, copy(ynew))
                end
                break
            end
            push!(tnewout, tspan[o.next])
            push!(ynewout, tspan[o.next] == tnew ? copy(ynew) : ntrp(tspan[o.next]))
            o.next += 1
        end
    end
    append!(o.tout, tnewout)
    append!(o.yout, ynewout)
    if o.outfcn !== nothing && !isempty(tnewout)
        T = mapreduce(eltype, promote_type, ynewout)
        Y = Matrix{T}(undef, length(o.outsel), length(tnewout))
        for k in eachindex(ynewout)
            Y[:, k] = ynewout[k][o.outsel]
        end
        st = o.outfcn(copy(tnewout), Y, "")
        return st === true || (st isa Number && st != 0)
    end
    return false
end

function _ode_output_done(o::_ODEOutput)
    o.outfcn === nothing || o.outfcn(Float64[], zeros(0, 0), "done")
    return nothing
end

function _ode_ymat(T, ys::Vector, neq::Int)
    Y = Matrix{T}(undef, neq, length(ys))
    for k in eachindex(ys)
        Y[:, k] = ys[k]
    end
    return Y
end

"""
Assemble the solver outputs according to `nargout`:
1 -> solution MStruct, 2 -> (t, y), 5 -> (t, y, te, ye, ie).
"""
function _ode_finish(a, o::_ODEOutput, ev, stats::MStruct, idata::MStruct,
                     nargout::Int; solvername = a.solver, T = a.T)
    _ode_output_done(o)
    if _ode_onoff(odeget(a.options, "Stats", "off"))
        println("$(stats.nsteps) successful steps")
        println("$(stats.nfailed) failed attempts")
        println("$(stats.nfevals) function evaluations")
        if isfield(stats, :npds)
            println("$(stats.npds) partial derivatives")
            println("$(stats.ndecomps) LU decompositions")
            println("$(stats.nsolves) solutions of linear systems")
        end
    end
    if nargout <= 1
        sol = MStruct()
        sol.solver = solvername
        sol.extdata = MStruct(odefun = a.raw.callback, options = a.options,
                              varargin = collect(Any, a.extras))
        sol.x = reshape(copy(o.tout), 1, :)
        sol.y = _ode_ymat(T, o.yout, a.neq)
        if ev !== nothing
            sol.xe = reshape(copy(ev.te), 1, :)
            sol.ye = _ode_ymat(T, ev.ye, a.neq)
            sol.ie = reshape(copy(ev.ie), 1, :)
        end
        sol.stats = stats
        sol.idata = idata
        return sol
    end
    tout = copy(o.tout)
    yout = permutedims(_ode_ymat(T, o.yout, a.neq))
    if nargout == 2
        return tout, yout
    end
    if ev === nothing
        te = Float64[]; ye = zeros(T, 0, a.neq); ie = Int[]
    else
        te = copy(ev.te)
        ye = permutedims(_ode_ymat(T, ev.ye, a.neq))
        ie = copy(ev.ie)
    end
    res = (tout, yout, te, ye, ie)
    return res[1:min(nargout, 5)]
end
