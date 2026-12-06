# Exercise the numerical paths with small, deterministic approximations.
@setup_workload begin
    @compile_workload begin
        # Resolve the slices at a second grid size to cache cross refinement.
        f = chebfun2((x, y) -> sin(x + y^2))
        sum2(f)
        f(0.2, 0.4)
        h = chebfun3((x, y, z) -> x + y * z)
        sum3(h)
    end
end
