# Exercise the numerical paths with small, deterministic approximations.
@setup_workload begin
    @compile_workload begin
        # Resolve the slices at a second grid size to cache cross refinement.
        f = chebfun2((x, y) -> cos(3x*y) + sin(2x)*cos(y))
        sum2(f)
        f(0.2, 0.4)
        g = chebfun2((x, y) -> x^2 + y^2 - 0.5)
        roots(g, chebfun2((x, y) -> x + y^2 - 0.25))
        h = chebfun3((x, y, z) -> cos(3x*y) * cos(z) + exp(x*y*z))
        sum3(h)
        chebfun3((x, y, z) -> cos(3x*y*z) + exp(x+y-z), "classic")
        rhs = chebfun2((x, y) -> sinpi(x) * sinpi(y))
        chebfun2_poisson(rhs, 0, 9, 9)
    end
end
