# Cover variable coefficients in the default collocation solve and the
# explicit Runge–Kutta driver with small problems.
@setup_workload begin
    _chebop_registerValsDisc!()
    let dom = [-1, 1]
        @compile_workload begin
            N = chebop((x, u) -> diff(u, 2) + x*u, dom, "dirichlet")
            N \ 1

            rhs = (t, y) -> [y[2], (1 - y[1]^2)*y[2] - y[1]]
            chebfun_ode45(rhs, [0, 1], [2, 0])
        end
    end
end
