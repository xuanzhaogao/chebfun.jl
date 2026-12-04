# Cache the small constructor and numerical paths used by this package.
@setup_workload begin
    @compile_workload begin
        g = chebfun2((x, y) -> cos(x * y))
        sum2(g)
        g(0.2, 0.4)
        chebfun3((x, y, z) -> x + y * z)
    end
end
