# Cache the small constructor and numerical paths used by this package.
@setup_workload begin
    @compile_workload begin
        s = spherefun((x, y, z) -> z)
        s(0.0, 0.0, 1.0)
    end
end
