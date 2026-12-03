# deval: evaluate the solution structure of an ODE/BVP solver.

"""
    sxint = deval(sol, xint)
    sxint = deval(sol, xint, idx)
    sxint, spxint = deval(sol, xint; nargout = 2)
    deval(xint, sol, ...)                  # MATLAB's alternative order

Evaluate the solution `sol` returned by `ode45, ode23, ode113, ode15s, ode23t,
ode78, ode89, bvp4c, bvp5c` at the points `xint` with the continuous
extension of the solver that produced it (as MATLAB's `deval`).  Returns a
`length(idx) x length(xint)` Matrix (all components by default); with
`nargout = 2` also the derivative.
"""
function deval(sol::MStruct, xint, idx = nothing; nargout::Int = 1)
    solver = String(sol.solver)
    xv = xint isa Number ? [Float64(xint)] : Vector{Float64}(vec(collect(xint)))
    if solver in ("bvp4c", "bvp5c", "bvp6c")
        return _bvp_deval(sol, xv, idx, nargout)
    end
    x = vec(sol.x)
    Y = sol.y
    n = length(x)
    neq = size(Y, 1)
    T = eltype(Y)
    sel = idx === nothing ? (1:neq) : Int.(vec(collect(idx)))
    S = zeros(T, length(sel), length(xv))
    SP = zeros(T, length(sel), length(xv))
    tdir = sign(x[end] - x[1])
    for (k, tt) in enumerate(xv)
        if n == 1
            tt == x[1] || cheb_error("MATLAB:deval:SolOutsideInterval",
                "Attempting to interpolate a solution defined only at $(x[1]).")
            S[:, k] = Y[sel, 1]
            continue
        end
        if tdir * (tt - x[1]) < 0 || tdir * (tt - x[end]) > 0
            cheb_error("MATLAB:deval:SolOutsideInterval",
                "Attempting to evaluate the solution outside the interval " *
                "[$(x[1]), $(x[end])] where it is defined.")
        end
        if tt == x[end]
            S[:, k] = Y[sel, end]
            if nargout > 1
                _, yp = _deval_step(solver, sol, n - 1, tt, true)
                SP[:, k] = yp[sel]
            end
            continue
        end
        # interval i with x[i] <= tt < x[i+1] (in the direction of integration)
        i = _deval_find(x, tt, tdir)
        if tt == x[i] && nargout == 1
            S[:, k] = Y[sel, i]
            continue
        end
        yi, ypi = _deval_step(solver, sol, i, tt, nargout > 1)
        S[:, k] = yi[sel]
        nargout > 1 && (SP[:, k] = ypi[sel])
    end
    return nargout > 1 ? (S, SP) : S
end

deval(xint::Union{Number,AbstractArray}, sol::MStruct, idx = nothing; nargout::Int = 1) =
    deval(sol, xint, idx; nargout = nargout)

function _deval_find(x::AbstractVector, tt::Real, tdir::Real)
    lo, hi = 1, length(x) - 1
    # find last i in 1:n-1 with tdir*(tt - x[i]) >= 0
    while lo < hi
        mid = (lo + hi + 1) >>> 1
        if tdir * (tt - x[mid]) >= 0
            lo = mid
        else
            hi = mid - 1
        end
    end
    return lo
end

function _deval_step(solver::String, sol::MStruct, i::Int, tt::Real, wantyp::Bool)
    x = vec(sol.x)
    if solver in ("ode45", "ode23", "ode78", "ode89")
        m = if solver == "ode45"
            _RK_DP5
        elseif solver == "ode23"
            _RK_BS3
        elseif solver == "ode78"
            _ode78_method
        else
            _ode89_method
        end
        id = sol.idata
        h = isfield(id, :h) ? id.h[i] : x[i+1] - x[i]
        F = id.f3d[:, :, i]
        idxNN = isfield(id, :idxNonNegative) ? id.idxNonNegative : Int[]
        yi = _rk_ntrp(m, tt, x[i], sol.y[:, i], h, F, idxNN)
        yp = wantyp ? _rk_ntrp_deriv(m, tt, x[i], h, F) : yi
        return yi, yp
    elseif solver == "ode113"
        return _ode113_deval(sol, i, tt, wantyp)
    elseif solver == "ode15s"
        return _ode15s_deval(sol, i, tt, wantyp)
    elseif solver == "ode23t"
        return _ode23t_deval(sol, i, tt, wantyp)
    end
    cheb_error("MATLAB:deval:InvalidSolver", "Unrecognized solver $(solver).")
end
