"""
    sol = ode78(odefun, tspan, y0[, opts])
    t, y = ode78(odefun, tspan, y0[, opts]; nargout = 2)
    t, y, te, ye, ie = ode78(odefun, tspan, y0[, opts]; nargout = 5)

Solve a nonstiff initial-value problem with Verner's efficient 8(7) pair.
The solution advances with the eighth-order formula and uses a seventh-order
continuous extension. The calling sequence and options are as in
[`ode45`](@ref), with default `Refine = 8`. Pass the solution structure to
[`deval`](@ref) to evaluate it between solver steps.
"""
Base.@nospecializeinfer ode78(@nospecialize(odefun), tspan, y0, options = nothing, extras...; nargout::Int = 1) =
    _ode_explicit_rk(_ode78_method, odefun, tspan, y0, options, extras, nargout)
