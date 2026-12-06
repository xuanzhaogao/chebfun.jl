# Cover variable coefficients in the default collocation solve and the
# explicit Runge–Kutta driver with small problems.
@setup_workload begin
    _chebop_registerValsDisc!()
    let dom = [-1, 1]
        @compile_workload begin
            N = chebop((x, u) -> diff(u, 2) + x*u, dom, "dirichlet")
            N \ 1

            rhs = (t, y) -> [y[2], (1 - y[1]^2)*y[2] - y[1]]
            tspan = [0.0, 1.0]
            sol = _ode_explicit_rk(_RK_DP5, rhs, tspan, [2, 0], nothing, (), 1)
            chebfun_odesol(sol, tspan)
        end
    end
end
