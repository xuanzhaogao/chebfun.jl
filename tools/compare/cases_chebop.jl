# chebop group cases (@chebop, @chebfun ODE/PDE methods):
# (name, MATLAB code, Julia code); both assign a numeric array to `out`.
CASES = [
    # --- linear BVPs
    ("linear BVP cc2", "N = chebop(@(x,u) diff(u,2) + x.*u, [0 pi]); N.lbc = 2; N.rbc = 3; x = chebfun(@(x) x, [0 pi]); u = N\\sin(x); out = [length(u); u([0.3; 1.7; 2.9])];",
                       "N = chebop((x,u) -> diff(u,2) + x .* u, [0, pi]); N.lbc = 2; N.rbc = 3; x = chebfun(x -> x, [0, pi]); u = N \\ sin(x); out = [length(u); u([0.3, 1.7, 2.9])]"),
    ("linear BVP ultraS", "N = chebop(@(x,u) diff(u,2) + x.*u, [0 pi]); N.lbc = 2; N.rbc = 3; x = chebfun(@(x) x, [0 pi]); p = cheboppref; p.discretization = @ultraS; u = solvebvp(N, sin(x), p); out = [length(u); u([0.3; 1.7; 2.9])];",
                          "N = chebop((x,u) -> diff(u,2) + x .* u, [0, pi]); N.lbc = 2; N.rbc = 3; x = chebfun(x -> x, [0, pi]); p = cheboppref(); p.discretization = ultraS; u = solvebvp(N, sin(x), p); out = [length(u); u([0.3, 1.7, 2.9])]"),
    ("linear BVP breaks", "N = chebop(@(x,u) diff(u,2) + abs(x-1).*u, [-1 0 pi]); N.lbc = 2; N.rbc = -1; x = chebfun(@(x) x, [-1 0 pi]); u = N\\sin(x); out = [length(u); u([-0.5; 0.3; 2.9])];",
                          "N = chebop((x,u) -> diff(u,2) + abs(x - 1) .* u, [-1, 0, pi]); N.lbc = 2; N.rbc = -1; x = chebfun(x -> x, [-1, 0, pi]); u = N \\ sin(x); out = [length(u); u([-0.5, 0.3, 2.9])]"),
    ("linear system", "N = chebop(@(x,u,v) [diff(u) - v; diff(v) + u], [0 1]); N.lbc = @(u,v) u-1; N.rbc = @(u,v) u; [u, v] = N\\0; out = [length(u); length(v); u(0.5); v(0.5)];",
                      "N = chebop((x,u,v) -> [diff(u) - v; diff(v) + u], [0, 1]); N.lbc = (u,v) -> u - 1; N.rbc = (u,v) -> u; u, v = mldivide(N, 0; nargout = 2); out = [length(u); length(v); u(0.5); v(0.5)]"),
    ("parameter ODE", "N = chebop(@(x,y,p) diff(y,2) + x.*y + p); N.lbc = @(y,p) [y-1; diff(y)]; N.rbc = @(y,p) y-1; r = N\\0; out = [length(r{1}); r{2}; r{1}(0.2)];",
                      "N = chebop((x,y,p) -> diff(y,2) + x .* y + p); N.lbc = (y,p) -> [y - 1; diff(y)]; N.rbc = (y,p) -> y - 1; r = N \\ 0; out = [length(r[1]); r[2]; r[1](0.2)]"),
    # --- nonlinear BVPs (Newton)
    ("Bratu Newton", "N = chebop(@(x,u) diff(u,2) - exp(u), [0 1]); N.lbc = 0; N.rbc = 0; [u, info] = solvebvp(N, 0); out = [length(u); length(info.normDelta); u(0.5); info.normDelta(1:3)];",
                     "N = chebop((x,u) -> diff(u,2) - exp(u), [0, 1]); N.lbc = 0; N.rbc = 0; u, info = solvebvp(N, 0; nargout = 2); out = [length(u); length(info.normDelta); u(0.5); info.normDelta[1:3]]"),
    ("nonlinear system", "N = chebop(@(x,u,v) [diff(u,2) + u.*v; diff(v,2) - sin(u)], [0 1]); N.bc = @(x,u,v) [u(0)-1; u(1); v(0); v(1)-1]; [u,v,info] = N\\0; out = [length(u); length(v); u(0.5); v(0.5); length(info.normDelta)];",
                         "N = chebop((x,u,v) -> [diff(u,2) + u .* v; diff(v,2) - sin(u)], [0, 1]); N.bc = (x,u,v) -> [u(0) - 1; u(1); v(0); v(1) - 1]; u, v, info = mldivide(N, 0; nargout = 3); out = [length(u); length(v); u(0.5); v(0.5); length(info.normDelta)]"),
    ("Carrier damped", "N = chebop(@(x,u) 0.01*diff(u,2) + 2*(1-x.^2).*u + u.^2, [-1 1]); N.bc = 0; N.init = chebfun(@(x) 2*(x.^2-1).*(1-2./(1+20*x.^2)), [-1 1]); [u, info] = solvebvp(N, 1); out = [length(u); length(info.normDelta); u(0.3)];",
                       "N = chebop((x,u) -> 0.01 * diff(u,2) + 2 * (1 - x .^ 2) .* u + u .^ 2, [-1, 1]); N.bc = 0; N.init = chebfun(x -> 2 * (x^2 - 1) * (1 - 2 / (1 + 20 * x^2)), [-1, 1]); u, info = solvebvp(N, 1; nargout = 2); out = [length(u); length(info.normDelta); u(0.3)]"),
    # --- eigenvalues
    ("eigs -u''", "N = chebop(@(u) -diff(u,2), [0 pi]); N.bc = 0; out = eigs(N, 5);",
                  "N = chebop(u -> -diff(u,2), [0, pi]); N.bc = 0; out = eigs(N, 5)"),
    ("eigs Schrodinger", "x = chebfun(@(x) x, [-3 3]); V = x.^2; L = chebop([-3 3]); L.lbc = 0; L.rbc = 0; L.op = @(x,u) -0.01*diff(u,2) + V.*u; out = sort(eigs(L, 4, 'sr'));",
                         "x = chebfun(x -> x, [-3, 3]); V = x .^ 2; L = chebop([-3, 3]); L.lbc = 0; L.rbc = 0; L.op = (x,u) -> -0.01 * diff(u,2) + V .* u; out = sort(eigs(L, 4, \"sr\"))"),
    # --- IVPs
    ("IVP ode113", "N = chebop(@(t,u) diff(u,2) + u, [0 10]); N.lbc = [1; 0]; u = N\\0; out = [length(u); u([2.5; 10])];",
                   "N = chebop((t,u) -> diff(u,2) + u, [0, 10]); N.lbc = [1; 0]; u = N \\ 0; out = [length(u); u([2.5, 10])]"),
    ("vdP IVP", "N = chebop(@(u) diff(u,2) - 2*(1-u.^2).*diff(u) + u, [0 10]); N.lbc = [2; 0]; u = N\\0; out = [length(u); u([3; 7])];",
                "N = chebop(u -> diff(u,2) - 2 * (1 - u .^ 2) .* diff(u) + u, [0, 10]); N.lbc = [2; 0]; u = N \\ 0; out = [length(u); u([3, 7])]"),
    # --- CHEBFUN ODE solvers
    ("chebfun.ode113 vdp", "vdp = @(t,y) [y(2); (1-y(1)^2)*y(2)-y(1)]; y = chebfun.ode113(vdp, [0 5], [2; 0], odeset('RelTol', 1e-8)); out = [length(y); y(2.5).'];",
                           "vdp = (t,y) -> [y[2]; (1 - y[1]^2) * y[2] - y[1]]; y = chebfun_ode113(vdp, [0, 5], [2; 0], odeset(\"RelTol\", 1e-8)); out = [length(y); vec(y(2.5))]"),
    ("chebfun.ode45 complex", "y = chebfun.ode45(@(x,u) 1i*u, [0 1], 1); out = [length(y); real(y(1)); imag(y(1))];",
                              "y = chebfun_ode45((x,u) -> 1im * u, [0, 1], 1); out = [length(y); real(y(1)); imag(y(1))]"),
    # --- PDE
    ("pde15s advection-diffusion", "f = chebfun(@(x) sin(pi*x), [-2.5 3]); bc.left = @(u) diff(u); bc.right = 0; uu = pde15s(@(t,x,u) .1*diff(u,2) + diff(u), 0:.5:1, f, bc, pdeset('plot','off')); out = feval(uu(:,end), [-1; 0; 2]);",
                                   "f = chebfun(x -> sin(pi*x), [-2.5, 3]); bc = MStruct(); bc.left = u -> diff(u); bc.right = 0; uu = pde15s((t,x,u) -> 0.1 * diff(u,2) + diff(u), 0:0.5:1, f, bc, pdeset(\"plot\", \"off\")); out = feval(extractColumns(uu, numColumns(uu)), [-1, 0, 2])"),
]
