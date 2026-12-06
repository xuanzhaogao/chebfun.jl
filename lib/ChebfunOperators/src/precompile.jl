# Exercise the two discretizations and the ODE drivers with small problems.
@setup_workload begin
    _chebop_registerValsDisc!()
    let dom = [-1, 1]
        @compile_workload begin
            N = chebop((x, u) -> diff(u, 2) + x .* u, dom, 2, 3)
            pref = cheboppref()
            pref.discretization = chebcolloc2
            solvebvp(N, chebfun(sin, dom), pref)

            N = chebop((x, u) -> diff(u, 2) + x .* u, dom, 2, 3)
            pref = cheboppref()
            pref.discretization = ultraS
            solvebvp(N, chebfun(sin, dom), pref)

            N = chebop(u -> diff(u, 2) + u.^2, dom, "dirichlet")
            N.init = chebfun(x -> 0.25 * (x^2 - 1), dom)
            solvebvp(N, 0, pref)

            rhs = (t, y) -> [y[2], (1 - y[1]^2)*y[2] - y[1]]
            tspan = [0.0, 1.0]
            sol = _ode_explicit_rk(_RK_DP5, rhs, tspan, [2, 0], nothing, (), 1)
            chebfun_odesol(sol, tspan)
            chebfun_ode113(rhs, [0, 1], [2, 0])
            chebfun_ode15s((t, y) -> [-100y[1], -y[2]], [0, 1], [1, 1])
        end

        # The constant-coefficient solve exercises a different assembly path.
        chebop(u -> diff(u, 2) - u, dom, "dirichlet") \ 1
    end
end
