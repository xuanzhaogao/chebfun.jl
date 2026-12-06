# Exercise low-rank construction and low-order solves on each domain.
@setup_workload begin
    s = spherefun((x, y, z) -> x * z)
    @compile_workload begin
        s(0.0, 0.0, 1.0)
        spherefun((x, y, z) -> cos(7x*y) + exp(3z*x))
        spherefun((x, y, z) -> z^2)
        diskfun((x, y) -> cos(7(x+y)) + sin(5x*y))
        spherefun_poisson(s, 0, 8)
        ballfun((x, y, z) -> x + y * z, [5, 8, 8])
    end
    spherefun_helmholtz(s, 1, 8)
    diskfun_poisson((th, r) -> -1 + 0 * th, th -> 0 * th, 8)
    poisson(ballfun(0), (lam, th) -> sin(lam) * sin(th), 7, 8, 9)
end
