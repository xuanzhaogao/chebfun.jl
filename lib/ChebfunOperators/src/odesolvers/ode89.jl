"""
    sol = ode89(odefun, tspan, y0[, opts])
    t, y = ode89(odefun, tspan, y0[, opts]; nargout = 2)
    t, y, te, ye, ie = ode89(odefun, tspan, y0[, opts]; nargout = 5)

Solve a nonstiff initial-value problem with Verner's robust 9(8) pair.
The solution advances with the ninth-order formula and uses an eighth-order
continuous extension. The calling sequence and options are as in
[`ode45`](@ref), with default `Refine = 8`. Pass the solution structure to
[`deval`](@ref) to evaluate it between solver steps.
"""
Base.@nospecializeinfer ode89(@nospecialize(odefun), tspan, y0, options = nothing, extras...; nargout::Int = 1) =
    _ode_explicit_rk(_ode89_method, odefun, tspan, y0, options, extras, nargout)
