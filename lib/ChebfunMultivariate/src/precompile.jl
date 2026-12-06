# Exercise the numerical paths with small, deterministic approximations.
@setup_workload begin
    @compile_workload begin
        f = chebfun2((x, y) -> cos(x * y))
        chebfun2((x, y) -> sin(x + y^2))
        g = chebfun2((x, y) -> x^2 + y^2 - 0.5)
        sum2(f)
        f(0.2, 0.4)
        roots(g, chebfun2((x, y) -> x + y^2 - 0.25))

        rhs = chebfun2((x, y) -> sinpi(x) * sinpi(y))
        chebfun2_poisson(rhs, 0, 9, 9)

        h = chebfun3((x, y, z) -> x + y * z)
        sum3(h)
        chebfun3((x, y, z) -> x * y * z + z^2, "classic")
    end
end
