# Small problems cover the discretizations, solves and ODE drivers used
# by the benchmark suite.
@setup_workload begin
    # Ultraspherical constraints use collocation before __init__ runs.
    _chebop_registerValsDisc!()
    let dom = [-1, 1]
        @compile_workload begin
            N = chebop(u -> diff(u, 2), dom, "dirichlet")
            N \ (-2)

            N = chebop((x, u) -> diff(u, 2) + x*u, dom, 2, 3)
            f = chebfun(sin, dom)
            pref = cheboppref()
            pref.discretization = ultraS
            solvebvp(N, f, pref)

            N = chebop(u -> diff(u, 2) + u.^2, dom, "dirichlet")
            solvebvp(N, 0.125, pref)

            ultraS_diffmat(16, 4)
            ultraS_convertmat(16, 0, 4)

            rhs = (t, y) -> [y[2], (1 - y[1]^2)*y[2] - y[1]]
            opts = odeset("RelTol", 1e-8, "AbsTol", 1e-10)
            chebfun_ode45(rhs, [0, 1], [2, 0], opts)
            chebfun_ode113(rhs, [0, 1], [2, 0], opts)
            stiff = (t, y) -> [y[2], 1000*(1 - y[1]^2)*y[2] - y[1]]
            chebfun_ode15s(stiff, [0, 1], [2, 0], opts)
        end
    end
end
