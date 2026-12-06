# Use low-order solves and smooth, low-rank data on each domain.
@setup_workload begin
    @compile_workload begin
        s = spherefun((x, y, z) -> x * z)
        s(0.0, 0.0, 1.0)
        spherefun_poisson(s, 0, 8)

        diskfun((x, y) -> x + y^2)
        diskfun_poisson((th, r) -> -1 + 0 * th, th -> 0 * th, 8)

        ballfun((x, y, z) -> x + y * z, [5, 8, 8])
        poisson(ballfun(0), (lam, th) -> sin(lam) * sin(th), 7, 8, 9)
    end
end
